"""
Spectral similarity search engine for MassFlow.

This module encapsulates the logic for comparing experimental mass spectra against
reference libraries. It provides a unified interface (`SimilarityEngine`) to classical
similarity algorithms (Cosine, Modified Cosine) backed by matchms. It handles score
calculation, result filtering/formatting, decoy generation, and FDR estimation.
"""

from __future__ import annotations

import concurrent.futures
import copy
import hashlib
import importlib.metadata
import logging
import math
from collections import defaultdict
from functools import wraps
from pathlib import Path
from typing import (
    TYPE_CHECKING,
    Any,
    Iterable,
    Iterator,
    List,
    Literal,
    Optional,
    Sequence,
    TypedDict,
    NotRequired,
)

import numpy as np
from matchms import Spectrum, calculate_scores

if TYPE_CHECKING:
    from MassFlow.hnsw import HNSWSpectralIndex

try:
    from matchms.similarity import (
        CosineGreedy,  # type: ignore[attr-defined]
        ModifiedCosine,  # type: ignore[attr-defined]
    )
except ImportError:
    from matchms.similarity import CosineGreedy
    from matchms.similarity import ModifiedCosineGreedy as ModifiedCosine

from MassFlow.cheminformatics import adduct_charge
from MassFlow.config import SimilarityConfig
from MassFlow.diagnostics import DiagnosticReason
from MassFlow.models import TriageProfile
from MassFlow.retention import get_retention_time_seconds
from MassFlow.protocols import MLEngineProtocol
from MassFlow.spectral_entropy import (
    SpectralEntropyUndefined,
    _entropy_score_prepared,
    entropy_similarity_prepared,
    prepare_spectrum,
)

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Optional machine-learning imports
# ---------------------------------------------------------------------------
# Deep learning and vector-based similarity engines (spec2vec, ms2deepscore,
# consensus, cascade) depend on PyTorch, Gensim, Spec2Vec, and MS2DeepScore.
# These are provided via the ``[ml]`` extra and are NOT required for the core
# classical scoring pipeline (cosine / modified_cosine).

_ML_INSTALL_MSG = (
    "This scoring engine requires the machine-learning extras. "
    "Install them with: pip install massflow-msms[ml]"
)

_HAS_TORCH = False
_HAS_GENSIM = False
_HAS_SPEC2VEC = False
_HAS_MS2DEEPSCORE = False
_HAS_ML = False

try:
    import torch  # noqa: F401

    _HAS_TORCH = True
except ImportError:
    pass

try:
    import gensim  # noqa: F401

    _HAS_GENSIM = True
except ImportError:
    pass

try:
    import spec2vec  # noqa: F401

    _HAS_SPEC2VEC = True
except ImportError:
    pass

try:
    import ms2deepscore  # noqa: F401

    _HAS_MS2DEEPSCORE = True
except ImportError:
    pass

_HAS_ML = _HAS_TORCH and _HAS_GENSIM and _HAS_SPEC2VEC and _HAS_MS2DEEPSCORE

if not _HAS_ML:
    missing = []
    if not _HAS_TORCH:
        missing.append("torch")
    if not _HAS_GENSIM:
        missing.append("gensim")
    if not _HAS_SPEC2VEC:
        missing.append("spec2vec")
    if not _HAS_MS2DEEPSCORE:
        missing.append("ms2deepscore")
    logger.info(
        "Machine-learning extras not fully available (missing: %s). "
        "Classical cosine / modified_cosine scoring remains fully functional. "
        "Install ML engines with: pip install massflow-msms[ml]",
        ", ".join(missing),
    )


def _require_reference_record_ids(
    references: Sequence[Spectrum],
    *,
    include_decoys: bool,
    seen_ids: set[str] | None = None,
) -> None:
    """Reject missing, duplicate, or target/decoy-colliding record IDs."""
    identifiers = [reference.get("id") for reference in references]
    if any(
        identifier is None
        or str(identifier).strip().lower() in {"", "none", "null", "nan"}
        for identifier in identifiers
    ):
        raise ValueError(
            "Reference spectra require non-empty unique record id values; load raw libraries "
            "with assign_record_ids=True or rebuild the store."
        )
    current_ids = [str(identifier) for identifier in identifiers]
    prior_ids = seen_ids if seen_ids is not None else set()
    if len(set(current_ids)) != len(current_ids) or any(
        identifier in prior_ids for identifier in current_ids
    ):
        raise ValueError(
            "Reference spectra require unique record id values; chemical identity is not "
            "spectral-record identity. Rebuild the library from raw sources."
        )
    all_ids = prior_ids | set(current_ids)
    if include_decoys and any(
        f"{identifier}_decoy" in all_ids for identifier in all_ids
    ):
        raise ValueError(
            "Reference record IDs collide with generated decoy id values; rename source "
            "IDs before rebuilding the library."
        )
    if seen_ids is not None:
        seen_ids.update(current_ids)


def _json_safe_metadata_value(value: Any) -> Any:
    """Convert one Spectrum metadata value to deterministic JSON data."""
    if isinstance(value, np.ndarray):
        return [_json_safe_metadata_value(item) for item in value.tolist()]
    if isinstance(value, np.generic):
        return _json_safe_metadata_value(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    if isinstance(value, dict):
        return {
            str(key): _json_safe_metadata_value(item) for key, item in value.items()
        }
    if isinstance(value, (list, tuple)):
        return [_json_safe_metadata_value(item) for item in value]
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    return str(value)


def _reference_metadata(reference: Spectrum) -> dict[str, Any]:
    """Return the complete source/acquisition metadata as JSON-safe values."""
    return {
        str(key): _json_safe_metadata_value(value)
        for key, value in reference.metadata.items()
    }


def calculate_mass_error_ppm(query_mz: float, ref_mz: float) -> float:
    """Calculate the mass error in parts-per-million (ppm).

    Mass error (ppm) = |query_mz - ref_mz| / ref_mz * 1e6

    Parameters
    ----------
    query_mz : float
        The precursor m/z of the query spectrum.
    ref_mz : float
        The precursor m/z of the reference spectrum.

    Returns
    -------
    float
        The absolute mass error in ppm.
    """
    return abs(query_mz - ref_mz) / ref_mz * 1e6


def yield_fixed_chunks(
    spectra: Iterable[Spectrum], chunk_size: int = 10000
) -> Iterator[List[Spectrum]]:
    """Yield spectra grouped into fixed-size chunks to optimize vectorized similarity operations."""
    current_chunk: List[Spectrum] = []

    for s in spectra:
        current_chunk.append(s)
        if len(current_chunk) >= chunk_size:
            yield current_chunk
            current_chunk = []

    if current_chunk:
        yield current_chunk


# Queries scored against one reference chunk per scoring block.
#
# The scoring matrix is dense and allocated per (reference chunk x query chunk),
# so its size -- not the library size -- sets peak memory. Reference chunks are
# 10 000 spectra and decoys double that, at 16 B per cell (score + matches), so
# a 1 000-query block costs ~320 MB instead of the ~16 GB a 50 000-spectrum
# query file would take in one block. Chunking the query dimension also keeps
# the per-query column reads cache-friendly.
_MAX_QUERIES_PER_SCORING_CHUNK = 1000


def _merge_decoy_diagnostics(per_chunk: list[dict[str, Any]]) -> dict[str, Any]:
    """Aggregate per-chunk decoy diagnostics into one search-level summary.

    A chunked (streamed) library search is ONE logical search: its decoy
    statistics must describe every chunk, not just the last one. Counts are
    summed and the best score is the maximum over finite values. Returned
    hits are counted separately after global ranking.
    """
    merged: dict[str, Any] = {
        "n_decoy_pairs_scored": 0,
        "n_decoy_scores_above_min_score": 0,
        "n_decoy_scores_above_gates": 0,
        "best_decoy_score": float("nan"),
    }
    best_score = float("nan")
    for chunk in per_chunk:
        if not chunk:
            continue
        for key in (
            "n_decoy_pairs_scored",
            "n_decoy_scores_above_min_score",
            "n_decoy_scores_above_gates",
        ):
            value = chunk.get(key)
            if isinstance(value, int):
                merged[key] += value
        score = chunk.get("best_decoy_score")
        if isinstance(score, float) and np.isfinite(score):
            best_score = (
                score if not np.isfinite(best_score) else max(best_score, score)
            )
    merged["best_decoy_score"] = best_score
    return merged


def _finalize_decoy_diagnostics(
    diagnostics: dict[str, Any], results: list[SearchResult], flags: list[str]
) -> None:
    """Report decoy survival for the logical search after final ranking."""
    returned = sum(1 for row in results if row.get("is_decoy", False))
    diagnostics["n_decoy_hits"] = returned
    diagnostics["decoy_null_empty"] = returned == 0
    if not returned:
        flags.append("decoy_null_empty")
        logger.warning(
            "Empty decoy null: %d decoy pairs scored, best decoy score %.4f; "
            "no decoy hit survived search filtering and ranking. "
            "No target-decoy error estimate is available.",
            diagnostics["n_decoy_pairs_scored"],
            diagnostics["best_decoy_score"],
        )


def _combine_scoring_failure_summaries(
    records: list[dict[str, Any]],
    *,
    candidate_pairs: int,
    undefined_reference_spectra: int,
    undefined_query_spectra: int,
) -> dict[str, Any]:
    """Aggregate per-chunk undefined-pair summaries into one search record.

    Candidate-pair partitions across streamed reference/query chunks are
    disjoint, so pair and reason counts sum. Candidate and undefined spectrum
    totals are supplied from the full stream because chunks without undefined
    pairs have no failure record and the same spectrum can appear in multiple
    query/reference chunk combinations.
    """
    merged = dict(records[-1])
    merged["candidate_pairs"] = int(candidate_pairs)
    merged["undefined_pairs"] = sum(
        int(record.get("undefined_pairs", 0)) for record in records
    )
    merged["undefined_reference_spectra"] = int(undefined_reference_spectra)
    merged["undefined_query_spectra"] = int(undefined_query_spectra)
    reasons: dict[str, int] = {}
    for record in records:
        for reason, count in dict(record.get("reasons", {})).items():
            reasons[str(reason)] = reasons.get(str(reason), 0) + int(count)
    merged["reasons"] = reasons
    return merged


def _extend_degraded_flags(target: list[str], engine: Any) -> None:
    """Copy unique degradation flags reported by a wrapped engine."""
    for flag in getattr(engine, "degraded_mode_flags", []) or []:
        if flag not in target:
            target.append(str(flag))


_SCORE_HISTOGRAM_EDGES = np.linspace(0.0, 1.0, 11, dtype=np.float64)


def _empty_score_distribution() -> dict[str, Any]:
    """Create fixed-bin counts for raw pair scores before the score gate."""
    return {
        "bin_edges": [float(edge) for edge in _SCORE_HISTOGRAM_EDGES],
        "counts": [0] * (len(_SCORE_HISTOGRAM_EDGES) - 1),
        "below_range": 0,
        "above_range": 0,
        "nonfinite": 0,
    }


def _score_distribution(scores: np.ndarray) -> dict[str, Any]:
    """Summarize pair scores without retaining a score trace."""
    values = np.asarray(scores, dtype=np.float64).reshape(-1)
    finite = np.isfinite(values)
    in_range = (
        finite
        & (values >= _SCORE_HISTOGRAM_EDGES[0])
        & (values <= _SCORE_HISTOGRAM_EDGES[-1])
    )
    histogram = np.histogram(values[in_range], bins=_SCORE_HISTOGRAM_EDGES)[0]
    return {
        "bin_edges": [float(edge) for edge in _SCORE_HISTOGRAM_EDGES],
        "counts": [int(count) for count in histogram],
        "below_range": int(np.count_nonzero(finite & (values < 0.0))),
        "above_range": int(np.count_nonzero(finite & (values > 1.0))),
        "nonfinite": int(np.count_nonzero(~finite)),
    }


def _merge_score_distributions(
    destination: dict[str, Any], source: dict[str, Any]
) -> None:
    """Sum fixed score-bin counts across queries or streamed chunks."""
    if destination["bin_edges"] != source["bin_edges"]:
        raise ValueError("cannot merge score distributions with different bin edges")
    destination["counts"] = [
        int(left) + int(right)
        for left, right in zip(destination["counts"], source["counts"])
    ]
    for field_name in ("below_range", "above_range", "nonfinite"):
        destination[field_name] += int(source[field_name])


_SEARCH_PAIR_COUNT_FIELDS = (
    "reference_pairs_total",
    "prefilter_pairs",
    "scored_pairs",
    "score_threshold_pass_pairs",
    "matched_peak_pass_pairs",
    "polarity_compatible_pairs",
    "rt_eligible_pairs",
    "eligible_before_top_n",
    "returned_by_search",
)


def _empty_search_pair_counts(reference_pairs: int) -> dict[str, Any]:
    """Create the sequential pair-stage counts for one query/reference class."""
    return {
        "reference_pairs_total": reference_pairs,
        "prefilter_pairs": 0,
        "scored_pairs": 0,
        "score_threshold_pass_pairs": 0,
        "matched_peak_pass_pairs": 0,
        "polarity_compatible_pairs": 0,
        "rt_eligible_pairs": 0,
        "eligible_before_top_n": 0,
        "returned_by_search": 0,
        "rejection_counts": {},
        "unattributable_pairs": 0,
        "stage_accounting_consistent": True,
        "score_distribution": _empty_score_distribution(),
    }


def _modified_cosine_precursor_undefined_reason(spectrum: Spectrum) -> str | None:
    """Return why modified cosine cannot score *spectrum*, or ``None``.

    Modified cosine needs both precursor m/z values to align precursor-shifted
    fragments; matchms asserts on a missing, non-numeric, non-finite or
    non-positive value. Missing is not zero: such a pair is undefined rather
    than being scored as an unshifted comparison.
    """
    raw = spectrum.get("precursor_mz")
    if raw is None:
        return "missing precursor m/z"
    if isinstance(raw, str):
        if raw.strip().lower() in {"", "na", "n/a", "nan", "none", "null"}:
            return "missing precursor m/z"
        try:
            value = float(raw.strip())
        except (TypeError, ValueError, OverflowError):
            return "invalid precursor m/z"
    elif isinstance(raw, bool):
        return "invalid precursor m/z"
    elif isinstance(raw, (int, float)):
        # matchms accepts exactly native int/float (and strings), not other
        # numeric scalar types such as numpy integers or Decimal.
        try:
            value = float(raw)
        except (TypeError, ValueError, OverflowError):
            return "invalid precursor m/z"
    else:
        return "invalid precursor m/z"
    if not math.isfinite(value):
        return "non-finite precursor m/z"
    if value <= 0.0:
        return "non-positive precursor m/z"
    return None


def _classical_spectrum_undefined_reason(
    spectrum: Spectrum, *, require_valid_precursor: bool = False
) -> str | None:
    """Return why classical scoring is undefined for *spectrum*, or ``None``.

    Empty spectra retain the historical matchms no-fragment-evidence behaviour
    (a computed zero score with zero matches) when the scorer does not require
    a precursor. A non-empty spectrum without a positive finite intensity, or
    containing non-finite m/z or intensity, is scientifically undefined instead:
    matchms would otherwise divide by zero or propagate a non-finite score.

    ``require_valid_precursor`` is used by modified cosine, whose matchms
    implementation reads a positive numeric precursor m/z for both spectra and
    raises ``AssertionError`` otherwise.
    """
    if require_valid_precursor:
        precursor_reason = _modified_cosine_precursor_undefined_reason(spectrum)
        if precursor_reason is not None:
            return precursor_reason
    peaks = np.asarray(spectrum.peaks.to_numpy, dtype=np.float64)
    if peaks.size == 0:
        return None
    if not (np.all(np.isfinite(peaks[:, 0])) and np.all(np.isfinite(peaks[:, 1]))):
        return "non-finite m/z or intensity"
    if not np.any(peaks[:, 1] > 0):
        return "no positive intensity"
    return None


def _effective_decoy_mask(
    all_references: list[Spectrum],
    ref_is_decoy: np.ndarray | None,
    n_targets: int,
) -> np.ndarray:
    """Resolve each reference's effective target/decoy identity from flags."""
    mask = np.asarray(
        [
            bool(reference.get("is_decoy", False)) or index >= n_targets
            for index, reference in enumerate(all_references)
        ],
        dtype=bool,
    )
    if ref_is_decoy is not None:
        supplied = np.asarray(ref_is_decoy, dtype=bool).reshape(-1)
        limit = min(supplied.size, mask.size)
        mask[:limit] = supplied[:limit]
    return mask


def _finish_search_pair_counts(counts: dict[str, Any]) -> None:
    """Derive disjoint rejection counts and flag non-monotone observations."""
    stages = (
        ("prefilter_rejected", "reference_pairs_total", "prefilter_pairs"),
        ("score_below_threshold", "scored_pairs", "score_threshold_pass_pairs"),
        (
            "insufficient_fragment_matches",
            "score_threshold_pass_pairs",
            "matched_peak_pass_pairs",
        ),
        (
            "polarity_incompatible",
            "matched_peak_pass_pairs",
            "polarity_compatible_pairs",
        ),
        (
            "rt_outside_tolerance",
            "polarity_compatible_pairs",
            "rt_eligible_pairs",
        ),
        (
            "candidate_ranked_below_limit",
            "eligible_before_top_n",
            "returned_by_search",
        ),
    )
    upward_deltas = [
        max(int(counts[after]) - int(counts[before]), 0)
        for _reason, before, after in stages
    ]
    unattributable_pairs = max(upward_deltas, default=0)
    counts["unattributable_pairs"] = unattributable_pairs
    counts["stage_accounting_consistent"] = unattributable_pairs == 0
    rejection_counts: dict[str, int] = {}
    for reason, before, after in stages:
        rejected = int(counts[before]) - int(counts[after])
        if reason == "prefilter_rejected":
            rejected -= unattributable_pairs
        if rejected > 0:
            rejection_counts[reason] = rejected
    counts["rejection_counts"] = rejection_counts


def _search_terminal_outcome(generation: str, target_counts: dict[str, Any]) -> str:
    """Choose one observed terminal query outcome from the target funnel."""
    if target_counts["returned_by_search"] > 0:
        return DiagnosticReason.CANDIDATE_RETURNED.value
    if target_counts.get("unattributable_pairs", 0) > 0:
        return DiagnosticReason.UNKNOWN.value
    if target_counts["prefilter_pairs"] == 0:
        if generation == "ms1_precursor_window":
            return DiagnosticReason.NO_PRECURSOR_CANDIDATES.value
        if generation == "modified_cosine_pair_prefilter":
            return DiagnosticReason.PREFILTER_REJECTED.value
    if target_counts["score_threshold_pass_pairs"] == 0:
        return DiagnosticReason.SCORE_BELOW_THRESHOLD.value
    if target_counts["matched_peak_pass_pairs"] == 0:
        return DiagnosticReason.INSUFFICIENT_FRAGMENT_MATCHES.value
    if target_counts["polarity_compatible_pairs"] == 0:
        return DiagnosticReason.POLARITY_INCOMPATIBLE.value
    if target_counts["rt_eligible_pairs"] == 0:
        return DiagnosticReason.RT_OUTSIDE_TOLERANCE.value
    if target_counts["eligible_before_top_n"] > target_counts["returned_by_search"]:
        return DiagnosticReason.CANDIDATE_RANKED_BELOW_LIMIT.value
    return DiagnosticReason.NO_ELIGIBLE_CANDIDATE.value


def _summarize_search_queries(
    algorithm: str,
    generation: str,
    queries: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Build pair-stage totals without retaining query-reference matrices."""
    totals = {kind: _empty_search_pair_counts(0) for kind in ("target", "decoy")}
    for query in queries.values():
        for kind in ("target", "decoy"):
            counts = query[kind]
            _finish_search_pair_counts(counts)
            for field_name in _SEARCH_PAIR_COUNT_FIELDS:
                totals[kind][field_name] += int(counts[field_name])
            totals[kind]["unattributable_pairs"] += int(counts["unattributable_pairs"])
            totals[kind]["stage_accounting_consistent"] = bool(
                totals[kind]["stage_accounting_consistent"]
                and counts["stage_accounting_consistent"]
            )
            _merge_score_distributions(
                totals[kind]["score_distribution"],
                counts["score_distribution"],
            )
            for reason, count in counts["rejection_counts"].items():
                totals[kind]["rejection_counts"][reason] = (
                    totals[kind]["rejection_counts"].get(reason, 0) + count
                )
        query["terminal_outcome"] = _search_terminal_outcome(
            generation, query["target"]
        )
    return {
        "status": "collected",
        "algorithm": algorithm,
        "candidate_generation": generation,
        "pair_stages": totals,
        "queries": queries,
    }


def _merge_query_diagnostic_counts(
    queries: dict[str, dict[str, Any]],
    chunk_queries: dict[str, dict[str, Any]],
) -> None:
    """Merge one chunk's query counts into the running per-query totals."""
    for query_id, query in chunk_queries.items():
        if query_id not in queries:
            queries[query_id] = {
                "query_id": query.get("query_id", query_id),
                "target": _empty_search_pair_counts(0),
                "decoy": _empty_search_pair_counts(0),
            }
        for kind in ("target", "decoy"):
            destination = queries[query_id][kind]
            source = query[kind]
            for field_name in _SEARCH_PAIR_COUNT_FIELDS:
                destination[field_name] += int(source[field_name])
            _merge_score_distributions(
                destination["score_distribution"],
                source["score_distribution"],
            )


def _finalize_search_diagnostics(
    algorithm: str,
    generation: str,
    queries: dict[str, dict[str, Any]],
    final_results: list[dict[str, Any]],
) -> dict[str, Any]:
    """Reconcile returned counts and summarize the running chunk totals."""
    final_by_query: dict[str, dict[str, int]] = {}
    for result in final_results:
        query_id = str(result["query_id"])
        counts = final_by_query.setdefault(query_id, {"target": 0, "decoy": 0})
        counts["decoy" if result.get("is_decoy", False) else "target"] += 1
    for query_id, query in queries.items():
        final_counts = final_by_query.get(query_id, {"target": 0, "decoy": 0})
        for kind in ("target", "decoy"):
            query[kind]["returned_by_search"] = final_counts[kind]
    return _summarize_search_queries(algorithm, generation, queries)


def _merge_search_diagnostics(
    per_chunk: list[dict[str, Any]],
    *,
    final_results: list[dict[str, Any]],
) -> dict[str, Any]:
    """Merge bounded query-stage counts from streamed library chunks."""
    if not per_chunk:
        return {}
    generation = str(per_chunk[0].get("candidate_generation", "unknown"))
    algorithm = str(per_chunk[0].get("algorithm", "unknown"))
    queries: dict[str, dict[str, Any]] = {}
    for chunk in per_chunk:
        _merge_query_diagnostic_counts(queries, chunk.get("queries", {}))
    return _finalize_search_diagnostics(algorithm, generation, queries, final_results)


def _handle_lazy_reference_spectra(func):
    """Decorator to allow search engines to lazily process generator inputs in chunks."""

    @wraps(func)
    def wrapper(
        self,
        query_spectra,
        reference_spectra,
        min_score=None,
        top_n=None,
        include_decoys=True,
        **kwargs,
    ):
        if not isinstance(reference_spectra, (list, tuple)):
            all_results = []
            processed_count = 0
            chunk_diagnostics: list[dict[str, Any]] = []
            merged_queries: dict[str, dict[str, Any]] = {}
            merged_generation = "unknown"
            merged_algorithm = "unknown"
            chunk_flags: list[str] = []
            scoring_failure_records: list[dict[str, Any]] = []
            total_candidate_pairs = 0
            undefined_reference_keys: set[int] = set()
            undefined_query_keys: set[int] = set()
            if hasattr(self, "_retrieval_diagnostics"):
                self._retrieval_diagnostics = {}
            if hasattr(self, "_degraded_flags"):
                self._degraded_flags = []
            if hasattr(self, "_decoy_diagnostics"):
                self._decoy_diagnostics = {}
            if hasattr(self, "_scoring_failures"):
                self._scoring_failures = {}
            if hasattr(self, "_scoring_candidate_pairs"):
                self._scoring_candidate_pairs = 0
            if hasattr(self, "_undefined_scoring_reference_keys"):
                self._undefined_scoring_reference_keys = set()
            if hasattr(self, "_undefined_scoring_query_keys"):
                self._undefined_scoring_query_keys = set()

            # When chunking, pre-computed ref_precursor_mzs / ref_is_decoy
            # arrays are aligned with the *full* library, not individual chunks.
            # Strip them to avoid incorrect indexing in sub-calls.
            chunk_kwargs = {
                k: v
                for k, v in kwargs.items()
                if k not in ("ref_precursor_mzs", "ref_is_decoy")
            }

            seen_reference_ids: set[str] = set()
            # Materialize the query chunks once: a generator query stream would
            # otherwise be exhausted by the first reference chunk. The chunks
            # hold references to spectra that are already in memory, so this
            # adds no payload copies.
            query_chunks = list(
                yield_fixed_chunks(
                    query_spectra, chunk_size=_MAX_QUERIES_PER_SCORING_CHUNK
                )
            )
            for chunk in yield_fixed_chunks(reference_spectra, chunk_size=10000):
                if not chunk:
                    continue

                _require_reference_record_ids(
                    chunk,
                    include_decoys=include_decoys,
                    seen_ids=seen_reference_ids,
                )
                processed_count += len(chunk)
                logger.debug(
                    f"Streaming library... scored against {processed_count} reference spectra so far."
                )

                for query_chunk in query_chunks:
                    all_results.extend(
                        func(
                            self,
                            query_chunk,
                            chunk,
                            min_score=min_score,
                            top_n=top_n,
                            include_decoys=include_decoys,
                            **chunk_kwargs,
                        )
                    )
                    total_candidate_pairs += int(
                        getattr(self, "_scoring_candidate_pairs", 0)
                    )
                    current_search_diagnostics = getattr(
                        self, "retrieval_diagnostics", {}
                    )
                    if current_search_diagnostics:
                        if not merged_queries:
                            merged_generation = str(
                                current_search_diagnostics.get(
                                    "candidate_generation", "unknown"
                                )
                            )
                            merged_algorithm = str(
                                current_search_diagnostics.get("algorithm", "unknown")
                            )
                        _merge_query_diagnostic_counts(
                            merged_queries,
                            current_search_diagnostics.get("queries", {}),
                        )
                    chunk_scoring_failures = dict(
                        getattr(self, "_scoring_failures", {}) or {}
                    )
                    if chunk_scoring_failures:
                        scoring_failure_records.append(chunk_scoring_failures)
                        undefined_reference_keys.update(
                            getattr(self, "_undefined_scoring_reference_keys", set())
                            or set()
                        )
                        undefined_query_keys.update(
                            getattr(self, "_undefined_scoring_query_keys", set())
                            or set()
                        )
                    decoy_diagnostics = getattr(self, "decoy_diagnostics", {})
                    if decoy_diagnostics:
                        chunk_diagnostics.append(dict(decoy_diagnostics))
                    chunk_flags.extend(getattr(self, "degraded_mode_flags", []) or [])

            # Re-publish the per-chunk records as one search-level record so the
            # caller sees the whole streamed search, not the last chunk only.
            if chunk_diagnostics and hasattr(self, "_decoy_diagnostics"):
                self._decoy_diagnostics = _merge_decoy_diagnostics(chunk_diagnostics)
            if chunk_flags and hasattr(self, "_degraded_flags"):
                merged_flags: list[str] = []
                for flag in chunk_flags:
                    if flag not in merged_flags:
                        merged_flags.append(flag)
                self._degraded_flags = merged_flags

            # Streamed searches must return the same query-major order as the
            # in-memory list path: queries in input order, each query's hits
            # by descending score then ascending reference id (with top_n
            # applied per query). Chunk boundaries are an execution detail and
            # must not change ranking or tie order.
            query_order: list[str] = []
            seen_query_ids: set[str] = set()
            for query_chunk in query_chunks:
                for query_index, query_spectrum in enumerate(query_chunk):
                    query_id = str(query_spectrum.get("id", f"query_{query_index}"))
                    if query_id not in seen_query_ids:
                        seen_query_ids.add(query_id)
                        query_order.append(query_id)
            grouped = defaultdict(list)
            for result in all_results:
                grouped[result["query_id"]].append(result)
            final_res = []
            ordered_query_ids = [
                query_id for query_id in query_order if query_id in grouped
            ]
            remaining_query_ids = sorted(
                query_id for query_id in grouped if query_id not in seen_query_ids
            )
            for query_id in ordered_query_ids + remaining_query_ids:
                hits = grouped[query_id]
                hits.sort(key=lambda hit: (-hit["score"], hit["reference_id"]))
                final_res.extend(hits if top_n is None else hits[:top_n])

            if chunk_diagnostics:
                _finalize_decoy_diagnostics(
                    self._decoy_diagnostics, final_res, self._degraded_flags
                )
            if merged_queries:
                self._retrieval_diagnostics = _finalize_search_diagnostics(
                    merged_algorithm,
                    merged_generation,
                    merged_queries,
                    final_res,
                )
            if scoring_failure_records:
                merged_scoring_failures = _combine_scoring_failure_summaries(
                    scoring_failure_records,
                    candidate_pairs=total_candidate_pairs,
                    undefined_reference_spectra=len(undefined_reference_keys),
                    undefined_query_spectra=len(undefined_query_keys),
                )
                if hasattr(self, "_scoring_failures"):
                    self._scoring_failures = merged_scoring_failures
                if self.config.collect_retrieval_diagnostics and hasattr(
                    self, "_retrieval_diagnostics"
                ):
                    self._retrieval_diagnostics["scoring_failures"] = dict(
                        merged_scoring_failures
                    )
            return final_res
        results = func(
            self,
            query_spectra,
            reference_spectra,
            min_score,
            top_n,
            include_decoys,
            **kwargs,
        )
        diagnostics = getattr(self, "_decoy_diagnostics", {})
        if diagnostics:
            _finalize_decoy_diagnostics(diagnostics, results, self._degraded_flags)
        return results

    return wrapper


class SearchResult(TypedDict):
    """Structured dictionary for search results."""

    query_id: str
    query_precursor_mz: float | None
    reference_id: str
    reference_name: str | None
    reference_precursor_mz: float | None
    score: float
    matched_peaks: int
    smiles: str | None
    inchikey: str | None
    is_decoy: bool
    q_value: float
    p_value: float | None
    annotation_tier: str | None
    structural_similarity: float | None
    mass_error_ppm: float | None
    score_breakdown: dict[str, float] | None
    search_domain: NotRequired[str]
    similarity_algorithm: NotRequired[str]
    peak_assignments: NotRequired[dict[str, Any] | None]
    confidence_state: NotRequired[str]
    confidence_q_value: NotRequired[float | None]
    confidence_method: NotRequired[str]
    confidence_scope: NotRequired[str]
    confidence_limitations: NotRequired[list[str]]
    reference_metadata: NotRequired[dict[str, Any]]


def _is_missing(val):
    if val is None:
        return True
    try:
        return np.isnan(float(val))
    except (ValueError, TypeError):
        return True


def _adduct_ion_mode_sign(adduct: str | None) -> int | None:
    """Return +1 or -1 for the ionisation mode implied by *adduct* notation.

    The resolved registry charge is authoritative, so ``[M+HCOO]-`` (negative,
    despite the ``+``) and ``[M+H-H2O]+`` (positive, despite the ``-``) are
    classified by chemistry rather than by the sign characters they contain.
    Notation the registry cannot resolve falls back to its trailing charge
    token; ``None`` means the mode could not be determined at all.
    """
    if adduct is None:
        return None
    charge = adduct_charge(adduct)
    if charge is not None:
        return 1 if charge > 0 else -1
    text = str(adduct).strip()
    if text.endswith("+"):
        return 1
    if text.endswith("-"):
        return -1
    return None


def _adduct_modes_compatible(ref_adduct: str | None, query_adduct: str | None) -> bool:
    """Return False if adducts belong to opposite ionisation modes.

    Positive-mode adducts (e.g. ``[M+H]+``) and negative-mode adducts
    (e.g. ``[M-H]-``) are physically incompatible. The mode is read from the
    resolved adduct chemistry, not from the mere presence of a ``+`` or ``-``
    character: ``[M+HCOO]-`` and ``[M+H-H2O]+`` are unambiguously negative and
    positive respectively even though each contains both characters. If either
    adduct has no determinable mode the pair is allowed through (no opinion).
    """
    ref_sign = _adduct_ion_mode_sign(ref_adduct)
    query_sign = _adduct_ion_mode_sign(query_adduct)
    if ref_sign is None or query_sign is None:
        return True
    return ref_sign == query_sign


_POLARITY_CONFLICT: int = 0


def _ionmode_sign(ionmode: Any) -> int | None:
    """Return +1 or -1 for explicit ``ionmode`` / ``ion_mode`` text."""
    if not isinstance(ionmode, str):
        return None
    normalized = ionmode.strip().lower()
    if normalized in {"positive", "pos", "p", "+"}:
        return 1
    if normalized in {"negative", "neg", "n", "-"}:
        return -1
    return None


def _charge_sign(charge: Any) -> int | None:
    """Return +1 or -1 for non-zero signed precursor charge metadata."""
    if charge is None or isinstance(charge, bool):
        return None
    numeric: float
    if isinstance(charge, str):
        text = charge.strip()
        if not text:
            return None
        if text.endswith(("+", "-")) and len(text) > 1:
            try:
                magnitude = float(text[:-1].strip())
            except ValueError:
                return None
            if not np.isfinite(magnitude) or magnitude <= 0.0:
                return None
            return 1 if text.endswith("+") else -1
        try:
            numeric = float(text)
        except ValueError:
            return None
    else:
        try:
            numeric = float(charge)
        except (TypeError, ValueError):
            return None
    if not np.isfinite(numeric) or numeric == 0.0:
        return None
    return 1 if numeric > 0.0 else -1


def _spectrum_polarity_state(spectrum: Spectrum) -> int | None:
    """Resolve ionisation polarity (+1/-1), conflict sentinel (0), or None.

    Uses ``adduct``, ``ionmode``/``ion_mode``, and signed ``charge``. Explicit
    contradiction between ``adduct`` and ``ionmode`` returns ``0`` so malformed
    records fail closed rather than leaking cross-polarity false hits, while
    explicit ``adduct`` or ``ionmode`` takes precedence over stale default
    ``charge`` values.
    """
    raw_adduct = spectrum.get("adduct")
    adduct_sign = _adduct_ion_mode_sign(
        raw_adduct if isinstance(raw_adduct, str) else None
    )
    raw_ionmode = spectrum.get("ionmode")
    if not isinstance(raw_ionmode, str) or not raw_ionmode.strip():
        raw_ionmode = spectrum.get("ion_mode")
    ionmode_sign = _ionmode_sign(raw_ionmode)
    if (
        adduct_sign is not None
        and ionmode_sign is not None
        and adduct_sign != ionmode_sign
    ):
        return _POLARITY_CONFLICT
    if adduct_sign is not None:
        return adduct_sign
    if ionmode_sign is not None:
        return ionmode_sign
    return _charge_sign(spectrum.get("charge"))


def _polarity_states_compatible(
    ref_polarity: int | None, query_polarity: int | None
) -> bool:
    """Return False for opposite or internally conflicting polarity states."""
    if ref_polarity == _POLARITY_CONFLICT or query_polarity == _POLARITY_CONFLICT:
        return False
    if ref_polarity is None or query_polarity is None:
        return True
    return ref_polarity == query_polarity


def _ms1_reference_missing_mask(ref_mzs: np.ndarray, missing: np.ndarray) -> np.ndarray:
    """Preserve the legacy non-positive reference sentinel as missing.

    Missing references are ``None``/``NaN`` or a finite non-positive sentinel.
    Infinite values are not missing: they are invalid masses and generate no
    window candidates.
    """
    return missing | (np.isfinite(ref_mzs) & (ref_mzs <= 0.0))


def _ms1_ppm_bounds(
    query_mzs: np.ndarray, resolution_ppm: float
) -> tuple[np.ndarray, np.ndarray]:
    """Enclose the float64 PPM predicate's accepted positive reference masses."""
    if resolution_ppm == 0.0:
        return query_mzs, query_mzs

    # Under round-to-nearest, each of subtraction, division and multiplication
    # can round down by at most unit roundoff (half of eps). Subnormal differences
    # of two float64 masses are exact. For distinct positive float64 masses the
    # relative difference is at least 2**-53, so division cannot underflow.
    # A finite accepted result thus bounds the real relative error by
    # (resolution_ppm / 1e6) / (1 - eps/2)**3. Inflate outward before solving.
    roundoff_margin = 1.0 + 4.0 * np.finfo(np.float64).eps
    with np.errstate(over="ignore", under="ignore"):
        ratio = np.nextafter(resolution_ppm / 1e6, np.inf)
        ratio = np.nextafter(ratio * roundoff_margin, np.inf)
        lower_denominator = np.nextafter(1.0 + ratio, np.inf)
        lower = np.nextafter(query_mzs / lower_denominator, -np.inf)
        if ratio >= 1.0:
            upper = np.full_like(query_mzs, np.inf)
        else:
            upper_denominator = np.nextafter(1.0 - ratio, -np.inf)
            upper = np.nextafter(query_mzs / upper_denominator, np.inf)
    return lower, upper


def _ms1_prefilter_pairs(
    ref_mzs: np.ndarray,
    ref_missing: np.ndarray,
    query_mzs: np.ndarray,
    query_missing: np.ndarray,
    ms1_tolerance: float,
    resolution_ppm: Optional[float],
) -> tuple[np.ndarray, np.ndarray]:
    """Generate unique MS1 candidate pairs for both prefilter implementations.

    A missing reference (``None``/``NaN`` or finite non-positive sentinel) or a
    missing query (``None``/``NaN``) bypasses the window. Infinite masses are
    invalid and generate no window pairs. A pair whose reference and query are
    both missing is emitted exactly once. Bypassing this candidate-generation
    filter is not identification evidence; the normal score, matched-peak, and
    physical-integrity gates still apply.
    """
    ref_valid = ~ref_missing & np.isfinite(ref_mzs) & (ref_mzs > 0.0)
    query_valid = ~query_missing & np.isfinite(query_mzs) & (query_mzs > 0.0)

    ref_valid_indices = np.flatnonzero(ref_valid)
    order = np.argsort(ref_mzs[ref_valid_indices], kind="stable")
    ref_sorted_indices = ref_valid_indices[order]
    ref_sorted_mzs = ref_mzs[ref_sorted_indices]

    valid_query_indices = np.flatnonzero(query_valid)
    # A negative or NaN tolerance passes no known-mass pair under <=.
    if resolution_ppm is not None and not resolution_ppm >= 0.0:
        valid_query_indices = valid_query_indices[:0]
    valid_query_mzs = query_mzs[valid_query_indices]

    if resolution_ppm is None:
        with np.errstate(over="ignore", invalid="ignore"):
            lower = valid_query_mzs - ms1_tolerance
            upper = valid_query_mzs + ms1_tolerance
    elif valid_query_indices.size:
        lower, upper = _ms1_ppm_bounds(valid_query_mzs, resolution_ppm)
    else:
        lower = upper = valid_query_mzs

    starts = np.searchsorted(ref_sorted_mzs, lower, side="left")
    ends = np.searchsorted(ref_sorted_mzs, upper, side="right")
    rows: List[int] = []
    cols: List[int] = []
    with np.errstate(over="ignore", under="ignore"):
        for query_idx, query_mz, start, end in zip(
            valid_query_indices, valid_query_mzs, starts, ends
        ):
            if start >= end:
                continue
            candidates = ref_sorted_indices[start:end]
            if resolution_ppm is not None and resolution_ppm > 0.0:
                candidate_mzs = ref_sorted_mzs[start:end]
                # Same operation order as calculate_mass_error_ppm. Overflow
                # produces +inf, which fails any finite tolerance.
                errors_ppm = np.abs(query_mz - candidate_mzs) / candidate_mzs * 1e6
                candidates = candidates[errors_ppm <= resolution_ppm]
            rows.extend(candidates.tolist())
            cols.extend([int(query_idx)] * len(candidates))

    n_queries = int(query_mzs.size)
    n_references = int(ref_mzs.size)
    for reference_idx in np.flatnonzero(ref_missing):
        rows.extend([int(reference_idx)] * n_queries)
        cols.extend(range(n_queries))
    for query_idx in np.flatnonzero(query_missing):
        rows.extend(range(n_references))
        cols.extend([int(query_idx)] * n_references)

    if np.any(ref_missing) and np.any(query_missing):
        unique_pairs = sorted(set(zip(rows, cols)))
        rows = [row for row, _ in unique_pairs]
        cols = [column for _, column in unique_pairs]

    return np.array(rows, dtype=np.intp), np.array(cols, dtype=np.intp)


def _ms1_prefilter(
    all_references: List[Spectrum],
    query_spectra: List[Spectrum],
    ms1_tolerance: float,
    resolution_ppm: Optional[float] = None,
) -> tuple[np.ndarray, ...]:
    """Perform MS1 precursor m/z pre-filtering using Da tolerance or optionally PPM resolution.

    PPM mode retrieves a conservative interval and applies the reference-relative
    float64 mass error predicate before fragment scoring.
    """
    ref_mzs_raw: list[Optional[float]] = [s.get("precursor_mz") for s in all_references]  # type: ignore[assignment]
    query_mzs_raw: list[Optional[float]] = [
        q.get("precursor_mz") for q in query_spectra
    ]  # type: ignore[assignment]

    ref_missing = np.array([_is_missing(r) for r in ref_mzs_raw], dtype=bool)
    query_missing = np.array([_is_missing(q) for q in query_mzs_raw], dtype=bool)
    ref_mzs = np.array(
        [float(r) if r is not None and not _is_missing(r) else 0.0 for r in ref_mzs_raw]
    )
    query_mzs = np.array(
        [
            float(q) if q is not None and not _is_missing(q) else 0.0
            for q in query_mzs_raw
        ]
    )
    ref_missing = _ms1_reference_missing_mask(ref_mzs, ref_missing)
    return _ms1_prefilter_pairs(
        ref_mzs,
        ref_missing,
        query_mzs,
        query_missing,
        ms1_tolerance,
        resolution_ppm,
    )


def _ms1_prefilter_arrays(
    ref_mzs: np.ndarray,
    query_spectra: List[Spectrum],
    ms1_tolerance: float,
    resolution_ppm: Optional[float] = None,
) -> tuple[np.ndarray, ...]:
    """Perform MS1 precursor m/z pre-filtering using pre-computed reference arrays.

    This is the L2-cached variant of ``_ms1_prefilter``. Instead of extracting
    precursor_mz from Spectrum objects, it consumes a flat ``float64`` numpy
    array produced during ``_init_worker``. Query precursor values are still
    extracted from the (typically small) query set; they are not pre-cached
    because the query list is per-file and relatively small.

    Returns the same (rows, cols) sparse index arrays as ``_ms1_prefilter``.
    """
    query_mzs_raw: list[Optional[float]] = [
        q.get("precursor_mz")
        for q in query_spectra  # type: ignore[assignment]
    ]
    query_missing = np.array([_is_missing(q) for q in query_mzs_raw], dtype=bool)
    query_mzs = np.array(
        [
            float(q) if q is not None and not _is_missing(q) else 0.0
            for q in query_mzs_raw
        ]
    )
    ref_mzs_array = np.asarray(ref_mzs, dtype=np.float64)
    ref_missing = _ms1_reference_missing_mask(ref_mzs_array, np.isnan(ref_mzs_array))
    return _ms1_prefilter_pairs(
        ref_mzs_array,
        ref_missing,
        query_mzs,
        query_missing,
        ms1_tolerance,
        resolution_ppm,
    )


# ---------------------------------------------------------------------------
# Entropy-based decoy generation (FDR calibration)
# ---------------------------------------------------------------------------
# Defaults for the entropy-preserving decoy generator. Spectral cosine /
# modified cosine are not metrics and naive fragment shuffling biases the
# target-decoy null distribution, so decoys are generated to preserve the
# precursor m/z and the spectral entropy — the ion information content —
# of their source spectra while randomizing the fragmentation pathways
# (intensity-to-position pairing and fragment positions).
#
# Spectral entropy (Li et al., Nat. Methods 2021) applies a square-root
# intensity weighting (w = I^0.5) before normalization so that a few intense
# base peaks do not dominate the information estimate while low-abundance
# peaks retain meaningful weight.  A hard baseline filter (peaks below
# ``min_relative_intensity`` × the base peak, default 1%) is applied FIRST so
# chemical noise cannot artificially inflate the entropy.

_DEFAULT_DECOY_MIN_RELATIVE_INTENSITY: float = 0.01
_DEFAULT_DECOY_MZ_SHIFT_DA: float = 1.0


def spectral_entropy(
    intensities: np.ndarray,
    min_relative_intensity: float = _DEFAULT_DECOY_MIN_RELATIVE_INTENSITY,
) -> float:
    """Compute the spectral entropy (nats) of fragment intensities.

    Follows the spectral-entropy definition of Li et al. (Nat. Methods 2021):

    1. **Hard baseline filter** — peaks below ``min_relative_intensity`` ×
       the base peak (default 1% of the base peak) are removed, so
       low-abundance chemical noise cannot artificially inflate the
       information content.
    2. **Square-root intensity weighting** — the remaining intensities are
       weighted as ``w = I**0.5`` and normalized to a probability vector;
       the entropy is ``H = -Σ p ln p``.  The sqrt weighting prevents a few
       intense base peaks from dominating the estimate (raw linear
       intensities would over-weight them).

    Parameters
    ----------
    intensities : np.ndarray
        One-dimensional fragment intensities. The entropy is invariant to
        global intensity scaling, so raw or normalized intensities give the
        same result.
    min_relative_intensity : float, optional
        Baseline noise floor as a fraction of the **base peak** (the maximum
        intensity). Peaks below ``min_relative_intensity × base_peak`` are
        excluded before weighting. Defaults to 0.01 (1% of the base peak).

    Returns
    -------
    float
        Spectral entropy in nats (natural logarithm). Returns 0.0 when fewer
        than two peaks survive filtering (a single-peak spectrum carries no
        information).

    Examples
    --------
    >>> spectral_entropy(np.array([1.0, 1.0]))
    0.6931...  # ln(2)
    """
    intensity_array = np.asarray(intensities, dtype=np.float64)
    if intensity_array.size == 0:
        return 0.0

    base_peak = float(np.max(intensity_array))
    if not np.isfinite(base_peak) or base_peak <= 0.0:
        return 0.0

    # Strict baseline filtering BEFORE the information estimate: noise
    # peaks below the relative floor of the base peak are discarded.
    keep_mask = intensity_array >= min_relative_intensity * base_peak
    kept = intensity_array[keep_mask]
    if kept.size < 2:
        return 0.0

    # Spectral entropy weighting: I^0.5 (sqrt) before normalization.
    weights = np.sqrt(kept)
    probabilities = weights / np.sum(weights)
    return float(-np.sum(probabilities * np.log(probabilities)))


def compare_target_decoy_entropy(
    target_spectra: Sequence[Spectrum],
    decoy_spectra: Sequence[Spectrum],
    min_relative_intensity: float = _DEFAULT_DECOY_MIN_RELATIVE_INTENSITY,
) -> dict[str, float]:
    """Compare Shannon entropy distributions of targets and decoys.

    Diagnostic for FDR calibration: entropy-preserving decoys should produce
    a target and decoy entropy distribution that do not systematically
    diverge. A large ``mean_abs_entropy_delta`` indicates biased decoy
    generation (e.g. unfiltered noise peaks or degenerate intensity
    profiles) and should be investigated before trusting q-values.

    Parameters
    ----------
    target_spectra : sequence of Spectrum
        Reference (target) spectra.
    decoy_spectra : sequence of Spectrum
        Generated decoy spectra, aligned one-to-one with the targets.
    min_relative_intensity : float, optional
        Relative intensity floor passed to :func:`spectral_entropy`.

    Returns
    -------
    dict[str, float]
        Summary with ``mean_target_entropy``, ``mean_decoy_entropy``,
        ``mean_abs_entropy_delta``, ``max_abs_entropy_delta`` and
        ``compared_pairs``. Empty inputs yield NaN statistics.

    Examples
    --------
    >>> compare_target_decoy_entropy(targets, decoys)
    {'mean_target_entropy': ..., 'mean_decoy_entropy': ..., ...}
    """
    target_entropies = np.array(
        [
            spectral_entropy(
                np.asarray(spectrum.peaks.intensities, dtype=np.float64),
                min_relative_intensity,
            )
            for spectrum in target_spectra
        ],
        dtype=np.float64,
    )
    decoy_entropies = np.array(
        [
            spectral_entropy(
                np.asarray(spectrum.peaks.intensities, dtype=np.float64),
                min_relative_intensity,
            )
            for spectrum in decoy_spectra
        ],
        dtype=np.float64,
    )

    compared_pairs = min(target_entropies.size, decoy_entropies.size)
    if compared_pairs == 0:
        return {
            "mean_target_entropy": np.nan,
            "mean_decoy_entropy": np.nan,
            "mean_abs_entropy_delta": np.nan,
            "max_abs_entropy_delta": np.nan,
            "compared_pairs": 0.0,
        }

    deltas = np.abs(
        target_entropies[:compared_pairs] - decoy_entropies[:compared_pairs]
    )
    return {
        "mean_target_entropy": float(np.mean(target_entropies)),
        "mean_decoy_entropy": float(np.mean(decoy_entropies)),
        "mean_abs_entropy_delta": float(np.mean(deltas)),
        "max_abs_entropy_delta": float(np.max(deltas)),
        "compared_pairs": float(compared_pairs),
    }


def generate_decoys(
    spectra: List[Spectrum],
    random_seed: int = 42,
    min_relative_intensity: float = _DEFAULT_DECOY_MIN_RELATIVE_INTENSITY,
    mz_shift_da: float = _DEFAULT_DECOY_MZ_SHIFT_DA,
) -> List[Spectrum]:
    """Generate entropy-preserving decoy spectra for target-decoy FDR.

    Naive fragment shuffling is replaced with entropy-based decoy generation.
    Each decoy preserves precursor metadata and the full peak count, permutes
    selected intensities and jitters fragment positions uniformly within
    +/-mz_shift_da. Some displacements remain inside scoring tolerance; no
    guarantee of fragment separation or credible incorrect-match chemistry follows.
    Permutation preserves the selected intensity multiset. Degenerate intensities
    may be tapered, changing entropy; that case is possible in measured spectra too.
    Recorded source entropy alone does not validate target/decoy exchangeability.
    Empty surviving nulls are explicitly diagnosed and have no statistical estimate.

    Parameters
    ----------
    spectra : list of Spectrum
        Reference spectra to decoy.
    random_seed : int, optional
        Seed for the decoy RNG (deterministic generation).
    min_relative_intensity : float, optional
        Baseline noise floor as a fraction of the **base peak**; peaks below
        ``min_relative_intensity × base_peak`` are excluded before entropy
        computation and decoy construction.
    mz_shift_da : float, optional
        Uniform per-peak m/z jitter (Da) applied to decoy fragment positions.

    Returns
    -------
    list of Spectrum
        One decoy per input spectrum, with ``id`` and ``compound_name``
        suffixed ``_decoy``, ``is_decoy=True``, and the preserved target
        spectral entropy recorded in the ``spectral_entropy`` metadata field.

    Examples
    --------
    >>> decoys = generate_decoys(reference_spectra)

    Notes
    -----
    **Chunk-invariance:** each spectrum derives its own RNG seed from a
    stable hash of ``(random_seed, m/z array, intensity array)``, so
    ``decoy(spectrum)`` depends only on the spectrum and the master seed.
    Decoys are therefore identical whether the library is processed in one
    pass or in chunks (e.g. the workflow's streaming-library path), which
    keeps the FDR null distribution identical across execution modes. The
    hash is content-based (not id-based) so it is stable across processes
    and does not depend on ``PYTHONHASHSEED``.
    """
    decoys: List[Spectrum] = []

    for spec in spectra:
        # Independent per-spectrum RNG stream derived from the spectrum's
        # content (see Notes above): chunk boundaries cannot change the
        # decoy of any spectrum.
        mz_array = np.asarray(spec.peaks.mz, dtype=np.float64)
        intensity_array = np.asarray(spec.peaks.intensities, dtype=np.float64)
        seed_digest = hashlib.sha256(
            str(random_seed).encode("ascii")
            + mz_array.tobytes()
            + intensity_array.tobytes()
        ).digest()
        rng = np.random.default_rng(int.from_bytes(seed_digest[:8], "little"))
        decoy_metadata = spec.metadata.copy()
        decoy_metadata["is_decoy"] = True
        decoy_id = str(spec.get("id", "unknown")) + "_decoy"
        decoy_metadata["id"] = decoy_id

        name = spec.get("compound_name") or spec.get("name")
        if name:
            decoy_metadata["compound_name"] = f"{name}_decoy"

        n_peaks = mz_array.size

        # Preserved ion information content (entropy) of the source.
        target_entropy = spectral_entropy(intensity_array, min_relative_intensity)
        decoy_metadata["spectral_entropy"] = target_entropy

        # Degenerate spectrum (no peaks / zero total intensity): nothing to
        # randomize; copy as-is.
        total_intensity = float(np.sum(intensity_array))
        if n_peaks == 0 or total_intensity <= 0.0:
            decoys.append(
                Spectrum(
                    mz=mz_array.copy(),
                    intensities=intensity_array.copy(),
                    metadata=decoy_metadata,
                )
            )
            continue

        # Strict baseline filtering BEFORE the entropy computation: peaks
        # below ``min_relative_intensity`` × the base peak are chemical noise
        # and must not skew the spectral entropy estimate. The *filter is only
        # used for the entropy*: the decoy keeps the source's complete peak
        # list, because the peak set (count and m/z density) is what decides
        # whether a spectrum can be matched at scoring tolerance. Deleting
        # noise peaks from the decoy would make every decoy systematically
        # less matchable than the library spectra it stands in for — a
        # target/decoy asymmetry that biases the FDR estimate.
        base_peak = float(np.max(intensity_array))
        if base_peak > 0.0:
            keep_mask = intensity_array >= min_relative_intensity * base_peak
        else:
            keep_mask = np.ones(n_peaks, dtype=bool)
        if int(np.count_nonzero(keep_mask)) < 2:
            # Very sparse spectra: fall back to the full peak list rather
            # than generating a degenerate single-peak decoy.
            keep_mask = np.ones(n_peaks, dtype=bool)

        filtered_intensities = intensity_array[keep_mask]
        n_filtered = filtered_intensities.size

        # Randomize the fragmentation pathways. A permutation of the filtered
        # intensity profile preserves the normalized intensity distribution
        # (and therefore the entropy) exactly. Baseline-noise peaks keep
        # their own (sub-floor) intensities, so the decoy's measured entropy
        # — computed after the same baseline filter — is still exactly the
        # source's: the base peak and the filtered profile are preserved as a
        # multiset, so the same peaks fall below the floor.
        decoy_intensities = intensity_array.copy()
        if np.unique(filtered_intensities).size < 2:
            # Permuting identical values is a no-op: taper instead so the
            # decoy is never identical to its source.
            taper = rng.uniform(0.5, 1.0, size=n_filtered)
            rng.shuffle(taper)
            decoy_intensities[keep_mask] = filtered_intensities * taper
        else:
            permutation = rng.permutation(n_filtered)
            if np.array_equal(permutation, np.arange(n_filtered)):
                permutation = np.roll(permutation, 1)
            decoy_intensities[keep_mask] = filtered_intensities[permutation]

        # Uniform fragment jitter can leave peaks within scoring tolerance.
        # Keep positions positive and sorted; exchangeability is unvalidated.
        position_jitter = rng.uniform(-mz_shift_da, mz_shift_da, size=n_peaks)
        decoy_mz = np.maximum(mz_array + position_jitter, 0.01)
        sort_order = np.argsort(decoy_mz)

        decoys.append(
            Spectrum(
                mz=decoy_mz[sort_order],
                intensities=decoy_intensities[sort_order],
                metadata=decoy_metadata,
            )
        )

    return decoys


def _validated_confidence_scores(values: np.ndarray) -> np.ndarray:
    """Reject nonfinite/non-real/non-vector inputs before ranking confidence."""
    array = np.asarray(values)
    if array.ndim != 1 or array.dtype.kind in {"b", "c"}:
        raise ValueError("Confidence score inputs must be one-dimensional real arrays.")
    try:
        array = np.asarray(values, dtype=np.float64)
    except (TypeError, ValueError) as error:
        raise ValueError(
            "Confidence score inputs must be numerical real arrays."
        ) from error
    if not np.all(np.isfinite(array)):
        raise ValueError("Confidence score inputs must contain only finite values.")
    return array


def calculate_empirical_p_values(
    target_scores: np.ndarray, decoy_scores: np.ndarray
) -> np.ndarray:
    """
    Calculate per-query empirical p-values against a decoy null distribution.

    COMPETITION UNIT (contract): inputs are per-query best scores, aligned
    with the target-decoy competition used by :func:`calculate_fdr`. Each
    entry of ``target_scores`` is ONE query's best (maximum) target score;
    each entry of ``decoy_scores`` is ONE query's best decoy score (only
    queries that produced at least one decoy hit).

    For a target score ``s`` the p-value is

        p = (1 + #{decoy scores >= s}) / (1 + #{decoy scores})

    i.e. the fraction of decoy competitions that matched or beat ``s``,
    with a +1 pseudo-count in numerator and denominator. Ties are counted
    against the target (conservative). When no decoy scores exist the
    null is empty and every p-value is 1.0 (no calibration possible).

    Uses binary search on sorted decoy scores for O(N log M) time and O(1)
    extra memory, avoiding the O(N x M) intermediate array that could
    exhaust RAM for very large libraries.

    Parameters
    ----------
    target_scores : np.ndarray
        Per-query best target scores. Shape: (N,), dtype: float.
    decoy_scores : np.ndarray
        Per-query best decoy scores. Shape: (M,), dtype: float.

    Returns
    -------
    np.ndarray
        Empirical p-values for each target score, same order as
        ``target_scores``.
    """
    target_scores = _validated_confidence_scores(target_scores)
    decoy_scores = _validated_confidence_scores(decoy_scores)
    if len(decoy_scores) == 0:
        return np.ones_like(target_scores)

    sorted_decoys = np.sort(decoy_scores)
    # For each target score, count how many decoy scores are >= it via binary search.
    positions = np.searchsorted(sorted_decoys, target_scores, side="left")
    greater_equal = len(decoy_scores) - positions

    # Apply +1 pseudo-count to numerator and denominator
    p_values = (greater_equal.astype(float) + 1.0) / (len(decoy_scores) + 1.0)
    return p_values


def calculate_fdr(
    target_scores: np.ndarray, decoy_scores: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Calculate per-query target-decoy competition (TDC) q-values.

    COMPETITION UNIT (contract): the unit of competition is the **query
    spectrum**, not the individual hit. ``target_scores`` and
    ``decoy_scores`` must be per-query best scores: each entry of
    ``target_scores`` is ONE query's best (maximum) score against the
    target library, and each entry of ``decoy_scores`` is ONE query's best
    score against the decoy library. Queries without a target hit do not
    appear in ``target_scores``; queries without a decoy hit do not appear
    in ``decoy_scores``. Multiple hits of the same query therefore never
    enter the competition more than once.

    Estimate: for a score threshold ``t``,

        FDR(t) = (1 + #{decoy scores >= t}) / #{target scores >= t}

    clipped to [0, 1]. The +1 pseudo-count prevents numerical zero. The q-value of a target
    score ``s`` is the monotone closure min_{t <= s} FDR(t). Interpreting
    this output as an error-rate estimate requires empirically unvalidated
    assumptions about incorrect target matches and the decoy population.

    TIES are evaluated as complete score thresholds: all targets and decoys
    at an equal score enter the counts together before monotone closure.

    This is a pooled query-maxima estimator, not a paired winner-take-all
    competition. A query can contribute to both score arrays. Null
    exchangeability, including across routed engines and score gates, is an
    empirical assumption, not established by using the same engine on each side.
    The +1 pseudo-count prevents numerical zeros; it does not prove error control.
    Empty-null outputs are historical rank diagnostics, not statistical bounds.

    Parameters
    ----------
    target_scores : np.ndarray
        Per-query best target scores. Shape: (N,), dtype: float.
    decoy_scores : np.ndarray
        Per-query best decoy scores. Shape: (M,), dtype: float.

    Returns
    -------
    tuple[np.ndarray, np.ndarray, np.ndarray]
        A tuple containing:
        - sorted_scores: Combined per-query target and decoy scores sorted
          in descending order (decoys first on ties). Shape: (N+M,).
        - q_values: q-values corresponding to each sorted score. Shape: (N+M,).
        - is_target: Boolean mask; True for target scores, False for decoys.
    """
    target_scores = _validated_confidence_scores(target_scores)
    decoy_scores = _validated_confidence_scores(decoy_scores)
    if len(target_scores) == 0 and len(decoy_scores) == 0:
        return np.array([]), np.array([]), np.array([], dtype=bool)

    if len(decoy_scores) == 0:
        # No null evidence: no calibration is possible. q = 1/cum_targets
        # (monotone-closed) is a legacy diagnostic shared by target queries;
        # no statistical error bound is established by an empty null.
        sort_idx = np.argsort(target_scores)[::-1]
        sorted_scores = target_scores[sort_idx]
        cum_targets = np.arange(1, len(sorted_scores) + 1)
        fdr = np.minimum(1.0 / cum_targets, 1.0)
        q_values = np.minimum.accumulate(fdr[::-1])[::-1]
        is_target = np.ones_like(sorted_scores, dtype=bool)
        return sorted_scores, q_values, is_target

    if len(target_scores) == 0:
        sort_idx = np.argsort(decoy_scores)[::-1]
        sorted_scores = decoy_scores[sort_idx]
        q_values = np.ones_like(sorted_scores, dtype=float)
        is_target = np.zeros_like(sorted_scores, dtype=bool)
        return sorted_scores, q_values, is_target

    scores = np.concatenate([target_scores, decoy_scores])
    is_target = np.concatenate(
        [
            np.ones(len(target_scores), dtype=bool),
            np.zeros(len(decoy_scores), dtype=bool),
        ]
    )

    # Sort descending by score; on ties, decoys (False) rank before targets
    # (True) so a tied decoy is always counted against the target.
    # lexsort uses the LAST key as the primary key: -scores descending,
    # then is_target ascending (decoys first) within ties.
    order = np.lexsort((is_target, -scores))
    sorted_scores = scores[order]
    sorted_is_target = is_target[order]

    cum_targets = np.cumsum(sorted_is_target)
    cum_decoys = np.cumsum(~sorted_is_target)

    # A threshold includes the ENTIRE equal-score block. Partial ranks inside
    # a tie are not attainable score thresholds and can undercount decoys.
    block_ends = np.flatnonzero(np.r_[sorted_scores[1:] != sorted_scores[:-1], True])
    complete_indices = np.repeat(block_ends, np.diff(np.r_[-1, block_ends]))
    complete_targets = cum_targets[complete_indices]
    complete_decoys = cum_decoys[complete_indices]

    # Conservative pseudo-count formula: FDR = (cum_decoys + 1) / cum_targets.
    # Leading decoy ranks have cum_targets == 0; their FDR is defined as 1.0.
    with np.errstate(divide="ignore", invalid="ignore"):
        fdr_raw = (complete_decoys + 1.0) / complete_targets
    fdr = np.where(complete_targets > 0, fdr_raw, 1.0)
    fdr = np.minimum(fdr, 1.0)

    # q-values: minimum FDR over all lower-scoring ranks (monotone closure).
    q_values = np.minimum.accumulate(fdr[::-1])[::-1]

    return sorted_scores, q_values, sorted_is_target


def calibrate_query_level_fdr(
    results: Sequence[SearchResult],
) -> tuple[dict[str, float], dict[str, float], dict[str, int]]:
    """Calibrate a flat list of search results with per-query TDC.

    The competition unit is the query spectrum (see :func:`calculate_fdr`):
    each query contributes its best target hit and its best decoy hit
    exactly once, regardless of how many hits it produced. Hits of the same
    query are therefore calibrated together, and duplicate scores across
    queries map to the same q-value.

    Parameters
    ----------
    results : list of dict
        ``SearchResult`` dicts (with ``query_id``, ``score``, ``is_decoy``)
        as returned by any similarity engine.

    Returns
    -------
    tuple[dict[str, float], dict[str, float], dict[str, int]]
        - ``q_by_query``: q-value per query id (1.0 when the query has no
          target hit and therefore no calibratable annotation).
        - ``p_by_query``: empirical p-value per query id (diagnostic; see
          :func:`calculate_empirical_p_values`).
        - ``summary``: counts for provenance reporting:
          ``n_competing_queries``, ``n_target_competitions``,
          ``n_decoy_competitions``.
    """
    best_target: dict[str, float] = {}
    best_decoy: dict[str, float] = {}
    for res in results:
        query_id = res.get("query_id")
        if query_id is None:
            continue
        score = float(res["score"])
        if not np.isfinite(score):
            raise ValueError("Confidence candidates require finite scores.")
        if res.get("is_decoy", False):
            if score > best_decoy.get(query_id, -np.inf):
                best_decoy[query_id] = score
        else:
            if score > best_target.get(query_id, -np.inf):
                best_target[query_id] = score

    query_ids = sorted(set(best_target) | set(best_decoy))
    target_scores = np.array(
        [best_target.get(q, -np.inf) for q in query_ids], dtype=np.float64
    )
    decoy_scores = np.array(
        [best_decoy.get(q, -np.inf) for q in query_ids], dtype=np.float64
    )

    # Only finite best scores enter the calibration: a query without a
    # target hit cannot be a discovery, and a query without a decoy hit
    # contributes nothing to the null.
    finite_targets = target_scores[np.isfinite(target_scores)]
    finite_decoys = decoy_scores[np.isfinite(decoy_scores)]

    q_by_query: dict[str, float] = {}
    p_by_query: dict[str, float] = {}

    if finite_targets.size > 0:
        sorted_scores, q_values, _ = calculate_fdr(finite_targets, finite_decoys)
        p_values = calculate_empirical_p_values(finite_targets, finite_decoys)

        ascending_scores = sorted_scores[::-1]
        ascending_q = q_values[::-1]

        # calculate_fdr assigns the complete-threshold q to the entire tie
        # block; selecting any equal-score position now gives the same value.
        q_by_score: dict[float, float] = {}
        for score in np.unique(finite_targets):
            index = int(np.searchsorted(ascending_scores, score, side="right")) - 1
            if index < 0:
                q_by_score[float(score)] = 1.0
            else:
                q_by_score[float(score)] = float(ascending_q[index])

        # p is a function of the score only; identical scores share it.
        p_by_score: dict[float, float] = {}
        for score, p_value in zip(finite_targets, p_values):
            p_by_score[float(score)] = float(p_value)

        for query_id, best in best_target.items():
            if np.isfinite(best):
                q_by_query[query_id] = q_by_score[float(best)]
                p_by_query[query_id] = p_by_score[float(best)]
            else:
                q_by_query[query_id] = 1.0
                p_by_query[query_id] = 1.0

    # Queries with no target hit cannot be annotated: uncalibrated.
    for query_id in query_ids:
        q_by_query.setdefault(query_id, 1.0)
        p_by_query.setdefault(query_id, 1.0)

    summary = {
        "n_competing_queries": len(query_ids),
        "n_target_competitions": int(finite_targets.size),
        "n_decoy_competitions": int(finite_decoys.size),
    }
    return q_by_query, p_by_query, summary


class _SpectralEntropyScorer:
    """Score-array contract for Li et al. entropy similarity.

    ``SimilarityEngine.search`` computes entropy pairs through
    :meth:`~MassFlow.similarity.SimilarityEngine._score_entropy_pairs`; this
    object only supplies the structured dtype the shared result extraction
    expects and carries the effective parameters for provenance/tests.
    """

    score_datatype = np.dtype([("score", np.float64), ("matches", np.int64)])

    def __init__(self, config: SimilarityConfig):
        self.tolerance = float(config.ms2_tolerance)
        self.weighted = bool(config.spectral_entropy_weighted)
        self.noise_threshold = config.spectral_entropy_noise_threshold
        self.algorithm = "spectral_entropy"


class SimilarityEngine:
    """Similarity search engine for classical spectral matching algorithms.

    Provides a unified interface to cosine, modified cosine, and spectral
    entropy similarity scoring. Handles candidate-domain selection (identity or
    hybrid), decoy generation, score calculation, and result extraction.
    """

    def __init__(self, config: SimilarityConfig):
        """Initialize the similarity search engine.

        Configures the underlying matchms similarity function based on the
        provided configuration. Supports 'cosine' and 'modified_cosine'.

        Parameters
        ----------
        config : SimilarityConfig
            The configuration object detailing the algorithm choice and
            tolerances.

        Raises
        ------
        ValueError
            If the configured algorithm is not supported.
        """
        self.config = config

        self.similarity_function: Any
        if self.config.algorithm == "cosine":
            self.similarity_function = CosineGreedy(tolerance=self.config.ms2_tolerance)
        elif self.config.algorithm == "modified_cosine":
            self.similarity_function = ModifiedCosine(
                tolerance=self.config.ms2_tolerance
            )
        elif self.config.algorithm == "spectral_entropy":
            self.similarity_function = _SpectralEntropyScorer(self.config)
        else:
            raise ValueError(f"Unsupported algorithm: {self.config.algorithm}")
        if (
            self.config.algorithm != "modified_cosine"
            and self.config.enable_numba_prefilter
        ):
            logger.warning(
                "enable_numba_prefilter is inert for algorithm=%r: the "
                "experimental prefilter exists only for modified_cosine.",
                self.config.algorithm,
            )

        # Per-search degradation record, reset at the start of every search and
        # read by the workflow (which transports it into the per-file sidecar
        # and the run provenance). Mirrors the ``degraded_mode_flags`` contract
        # of the meta-engines (consensus/cascade/router).
        self._degraded_flags: list[str] = []
        # Decoy-side diagnostics of the most recent search: how many decoy
        # pairs were scored, how good the best decoy hit was, and whether any
        # decoy hit reached the configured gates. This is what distinguishes
        # "decoys were scored and none qualified" (an empty decoy null: the
        # q-values are legacy 1/N rank diagnostics) from "decoys were never scored"
        # (a plumbing failure).
        self._decoy_diagnostics: dict[str, Any] = {}
        self._retrieval_diagnostics: dict[str, Any] = {}
        # Counts of scientifically undefined candidate pairs in the most recent
        # search. Undefined pairs are never reported as a computed 0.0 score.
        self._scoring_failures: dict[str, Any] = {}
        self._scoring_candidate_pairs: int = 0
        self._undefined_scoring_reference_keys: set[int] = set()
        self._undefined_scoring_query_keys: set[int] = set()

    @property
    def retrieval_diagnostics(self) -> dict[str, Any]:
        """Bounded per-query stage counts from the most recent search call."""
        return copy.deepcopy(self._retrieval_diagnostics)

    @property
    def degraded_mode_flags(self) -> list[str]:
        """Degradation markers recorded by the most recent ``search()`` call.

        Values: ``decoy_null_empty`` when decoys were generated and scored but
        no decoy hit remained after final ranking (score/matched-peak gates and
        any global top-N limit).
        """
        return list(self._degraded_flags)

    @property
    def decoy_diagnostics(self) -> dict[str, Any]:
        """Decoy-side search statistics of the most recent ``search()`` call.

        Returns
        -------
        dict
            ``n_decoy_pairs_scored`` (reference-query pairs on the decoy side),
            ``best_decoy_score`` (highest decoy score of any pair, before the
            gates), ``n_decoy_scores_above_min_score`` (decoy pairs whose score
            alone would pass the score gate), ``n_decoy_hits`` (decoy hits
            returned after final ranking) and ``decoy_null_empty``. Empty when
            the last search ran with ``include_decoys=False``.
        """
        return dict(self._decoy_diagnostics)

    @_handle_lazy_reference_spectra
    def search(
        self,
        query_spectra: List[Spectrum],
        reference_spectra: Iterable[Spectrum],
        min_score: float | None = None,
        top_n: int | None = None,
        include_decoys: bool = True,
        ref_precursor_mzs: np.ndarray | None = None,
        ref_is_decoy: np.ndarray | None = None,
        decoy_min_relative_intensity: float | None = None,
        decoy_mz_shift_da: float | None = None,
    ) -> List[SearchResult]:
        """Run a similarity search of query spectra against a reference library.

        This method computes a full NxM similarity matrix between the reference
        spectra and the query spectra using the configured algorithm. It leverages
        vectorized numpy operations to efficiently filter the results based on
        minimum score and minimum matched peaks. It then extracts the top N
        matches for each query and compiles the metadata into a structured list.

        Parameters
        ----------
        query_spectra : List[matchms.Spectrum]
            A list of experimental spectrum objects to be annotated.
        reference_spectra : List[matchms.Spectrum]
            A list of reference spectrum objects forming the library.
        min_score : float or None, optional
            An optional override for the minimum score threshold. If None, the
            value from the initial configuration is used.
        top_n : int or None, optional
            An optional override for the maximum number of results to return per
            query spectrum after score, matched-peak, adduct-mode, and retention-
            time filtering. If None, all eligible matches are returned.
        include_decoys : bool, optional
            If True, generate and search against decoy spectra for FDR calculation.
            If False, search only against the provided reference_spectra. Default
            is True.
        ref_precursor_mzs : np.ndarray or None, optional
            Pre-computed flat ``float64`` array of reference precursor m/z values,
            aligned with ``reference_spectra``. When provided, the MS1 pre-filter
            uses this array directly instead of extracting precursor_mz from
            Spectrum objects, eliminating per-call pyteomics/object overhead.
        ref_is_decoy : np.ndarray or None, optional
            Pre-computed flat ``bool`` array indicating which references are decoys.
            When provided alongside ``ref_precursor_mzs``, the array length must
            match ``len(reference_spectra)``.
        decoy_min_relative_intensity : float or None, optional
            Baseline noise floor (fraction of the base peak) used when this
            call generates decoys (``include_decoys=True``). When None, the
            module default (1% of base peak) is used. Keeps decoys identical
            to those generated by the parent workflow's config-driven call.
        decoy_mz_shift_da : float or None, optional
            Per-peak m/z jitter (Da) used when this call generates decoys.
            When None, the module default (1.0 Da) is used.

        Returns
        -------
        List[SearchResult]
            A list of dictionaries, where each dictionary represents a successful
            match and contains relevant metadata (e.g., query ID, reference name,
            score, SMILES).
        """
        # Per-search diagnostics always reset so an empty search never carries
        # stale state from an earlier call.
        self._degraded_flags = []
        self._decoy_diagnostics = {}
        self._retrieval_diagnostics = {}
        self._scoring_failures = {}
        self._scoring_candidate_pairs = 0
        self._undefined_scoring_reference_keys = set()
        self._undefined_scoring_query_keys = set()
        if not query_spectra or not reference_spectra:
            return []

        cutoff = min_score if min_score is not None else self.config.min_score

        ref_list = list(reference_spectra)
        _require_reference_record_ids(ref_list, include_decoys=include_decoys)

        if include_decoys:
            effective_decoy_shift = (
                decoy_mz_shift_da
                if decoy_mz_shift_da is not None
                else _DEFAULT_DECOY_MZ_SHIFT_DA
            )
            if effective_decoy_shift < self.config.ms2_tolerance:
                logger.warning(
                    "decoy_mz_shift_da=%.4g Da is below the MS2 scoring "
                    "tolerance (%.4g Da): shifted decoy peaks may still match "
                    "source peaks. This does not establish the direction of "
                    "confidence error or calibrated FDR.",
                    effective_decoy_shift,
                    self.config.ms2_tolerance,
                )
            decoy_spectra = generate_decoys(
                ref_list,
                min_relative_intensity=(
                    decoy_min_relative_intensity
                    if decoy_min_relative_intensity is not None
                    else _DEFAULT_DECOY_MIN_RELATIVE_INTENSITY
                ),
                mz_shift_da=effective_decoy_shift,
            )
            all_references = ref_list + decoy_spectra
            n_targets = len(ref_list)
        else:
            all_references = ref_list
            n_targets = len(all_references)

        n_queries = len(query_spectra)
        effective_decoy_mask = _effective_decoy_mask(
            all_references, ref_is_decoy, n_targets
        )
        n_effective_targets = int(np.count_nonzero(~effective_decoy_mask))
        n_effective_decoys = int(np.count_nonzero(effective_decoy_mask))
        prefilter_pair_rows: np.ndarray | None = None
        prefilter_pair_cols: np.ndarray | None = None
        candidate_generation = "full_scoring"
        prefilter_eligible: np.ndarray | None = None

        # ------------------------------------------------------------------
        # Candidate generation & scoring
        # ------------------------------------------------------------------
        # Candidate eligibility (search_domain) and scoring are separate:
        #
        # * identity: only reference/query pairs inside the declared MS1 window
        #   are candidates; missing precursor values bypass the window exactly
        #   as before. Cosine's historical behaviour.
        # * hybrid: every reference is a candidate; modified cosine's
        #   historical behaviour. Cosine and spectral entropy score the same
        #   unshifted peak arrays, just without the precursor gate.
        #
        # Each path returns a dense structured array of shape
        # (n_refs, n_queries) with 'score' and 'matches' columns. Pair-based
        # paths also set ``prefilter_eligible`` so a zero-filled, unscored cell
        # can never be mistaken for a computed zero.
        domain = self.config.effective_search_domain
        explicit_domain = self.config.search_domain is not None
        peak_prefilter_applied = False

        def _precursor_pairs() -> tuple[np.ndarray, np.ndarray]:
            ms1_tol = getattr(self.config, "ms1_tolerance", 0.02)
            res_ppm = getattr(self.config, "resolution_ppm", None)
            if ref_precursor_mzs is not None:
                result = _ms1_prefilter_arrays(
                    ref_precursor_mzs, query_spectra, ms1_tol, res_ppm
                )
            else:
                result = _ms1_prefilter(all_references, query_spectra, ms1_tol, res_ppm)
            return np.asarray(result[0], dtype=np.intp), np.asarray(
                result[1], dtype=np.intp
            )

        def _all_pairs() -> tuple[np.ndarray, np.ndarray]:
            rows = np.repeat(np.arange(len(all_references), dtype=np.intp), n_queries)
            columns = np.tile(np.arange(n_queries, dtype=np.intp), len(all_references))
            return rows, columns

        def _score_pairs_with_matchms(
            rows: np.ndarray, columns: np.ndarray
        ) -> tuple[np.ndarray, np.ndarray]:
            return self._score_classical_pairs(
                all_references, query_spectra, rows, columns
            )

        if self.config.algorithm == "spectral_entropy":
            if domain == "identity":
                idx_row, idx_col = _precursor_pairs()
                candidate_generation = "spectral_entropy_identity_precursor_window"
            else:
                idx_row, idx_col = _all_pairs()
                candidate_generation = "spectral_entropy_hybrid_all_pairs"
            prefilter_pair_rows = np.asarray(idx_row, dtype=np.intp)
            prefilter_pair_cols = np.asarray(idx_col, dtype=np.intp)
            scores_array, prefilter_eligible = self._score_entropy_pairs(
                all_references,
                query_spectra,
                prefilter_pair_rows,
                prefilter_pair_cols,
            )
            peak_prefilter_applied = True

        elif self.config.algorithm == "modified_cosine" and domain == "identity":
            idx_row, idx_col = _precursor_pairs()
            prefilter_pair_rows = np.asarray(idx_row, dtype=np.intp)
            prefilter_pair_cols = np.asarray(idx_col, dtype=np.intp)
            candidate_generation = "modified_cosine_identity_precursor_window"
            scores_array, prefilter_eligible = _score_pairs_with_matchms(
                prefilter_pair_rows, prefilter_pair_cols
            )
            peak_prefilter_applied = True

        elif (
            self.config.algorithm == "modified_cosine"
            and self.config.enable_numba_prefilter
            and not explicit_domain
            and self.config.min_matched_peaks > 0
            and hasattr(self.similarity_function, "sparse_array")
        ):
            # Legacy opt-in approximation. It is skipped whenever a
            # search_domain is stated explicitly so the declared candidate
            # domain is scored exhaustively.
            from MassFlow.acceleration import _HAS_NUMBA, prefilter_candidate_pairs

            if _HAS_NUMBA:
                idx_row, idx_col = prefilter_candidate_pairs(
                    all_references,
                    query_spectra,
                    tolerance=self.config.ms2_tolerance,
                    min_matches=self.config.min_matched_peaks,
                    algorithm="modified_cosine",
                )
                prefilter_pair_rows = np.asarray(idx_row, dtype=np.intp)
                prefilter_pair_cols = np.asarray(idx_col, dtype=np.intp)
                candidate_generation = "modified_cosine_pair_prefilter"
                scores_array, prefilter_eligible = _score_pairs_with_matchms(
                    prefilter_pair_rows, prefilter_pair_cols
                )
                peak_prefilter_applied = True
                logger.debug(
                    "Numba peak prefilter: %d/%d pairs survived for scoring "
                    "(min_matched_peaks=%d, tolerance=%.4f).",
                    len(idx_row),
                    len(all_references) * n_queries,
                    self.config.min_matched_peaks,
                    self.config.ms2_tolerance,
                )

        # MS1 Pre-filtering for cosine with sparse array support.
        # When ref_precursor_mzs is provided (L2 cache), use it directly to
        # avoid Spectrum-object property lookups in the hot path.
        if (
            not peak_prefilter_applied
            and self.config.algorithm == "cosine"
            and domain == "identity"
            and hasattr(self.similarity_function, "sparse_array")
        ):
            idx_row, idx_col = _precursor_pairs()
            prefilter_pair_rows = np.asarray(idx_row, dtype=np.intp)
            prefilter_pair_cols = np.asarray(idx_col, dtype=np.intp)
            candidate_generation = "ms1_precursor_window"
            scores_array, prefilter_eligible = _score_pairs_with_matchms(
                prefilter_pair_rows, prefilter_pair_cols
            )

        elif not peak_prefilter_applied:
            # Full exhaustive scoring within the declared candidate domain.
            # Log an informational message if the user explicitly configured
            # PPM-based MS1 pre-filtering, which cannot apply without an
            # identity precursor gate.
            if (
                getattr(self.config, "resolution_ppm", None) is not None
                and domain == "hybrid"
            ):
                logger.info(
                    "resolution_ppm is configured but is not applied in the "
                    "hybrid search domain: candidates are not precursor-gated. "
                    "Use search_domain='identity' or algorithm='cosine' to "
                    "pre-filter by precursor mass before scoring."
                )
            # matchms divides by the spectrum norm when peaks match, so a
            # non-empty zero-intensity (or non-finite) spectrum raises or
            # yields a non-finite score. Modified cosine also asserts on a
            # missing or invalid precursor m/z. Score only defined pairs and
            # leave undefined pairs unscored, as the pair-based and entropy
            # paths do.
            require_valid_precursor = self.config.algorithm == "modified_cosine"
            has_undefined_spectrum = any(
                _classical_spectrum_undefined_reason(
                    spectrum, require_valid_precursor=require_valid_precursor
                )
                is not None
                for spectrum in all_references
            ) or any(
                _classical_spectrum_undefined_reason(
                    spectrum, require_valid_precursor=require_valid_precursor
                )
                is not None
                for spectrum in query_spectra
            )
            if has_undefined_spectrum:
                all_pair_rows, all_pair_cols = _all_pairs()
                scores_array, prefilter_eligible = self._score_classical_pairs(
                    all_references, query_spectra, all_pair_rows, all_pair_cols
                )
            else:
                try:
                    scores_obj = calculate_scores(
                        references=all_references,  # type: ignore
                        queries=query_spectra,  # type: ignore
                        similarity_function=self.similarity_function,
                        is_symmetric=False,
                        array_type="sparse",
                    )
                except Exception as e:
                    logger.error(
                        f"Vectorized similarity calculation failed: {e}",
                        extra={
                            "step": "calculate_scores",
                            "num_queries": len(query_spectra),
                            "num_references": len(all_references),
                            "algorithm": self.config.algorithm,
                        },
                        exc_info=True,
                    )
                    raise

                # Safely extract numpy array (handles matchms >= 0.24 StackedSparseArray)
                scores_data = scores_obj.scores
                if hasattr(scores_data, "to_array"):
                    scores_array = scores_data.to_array()
                else:
                    scores_array = np.asarray(scores_data)

        self._scoring_candidate_pairs = (
            int(prefilter_pair_rows.size)
            if prefilter_pair_rows is not None
            else len(all_references) * n_queries
        )
        results: List[SearchResult] = []

        # Extract score and matched-peaks columns from the structured array
        assert scores_array is not None, "scores_array should not be None"
        assert scores_array.dtype.names is not None, (
            "Expected structured array with named fields"
        )
        score_cols = [c for c in scores_array.dtype.names if "score" in c.lower()]
        match_cols = [c for c in scores_array.dtype.names if "matches" in c.lower()]

        if not score_cols:
            raise ValueError(
                f"Could not resolve 'score' column in array fields: {scores_array.dtype.names}"
            )
        if not match_cols:
            raise ValueError(
                f"Could not resolve 'matches' column in array fields: {scores_array.dtype.names}"
            )

        # ``asarray`` keeps the existing float64 column instead of the copy
        # ``astype(float)`` always makes: the structured matrix already holds
        # score as float64, so the copy only doubled the peak footprint of the
        # largest allocation in the search.
        numeric_scores = np.asarray(scores_array[score_cols[0]], dtype=np.float64)
        matches_count = scores_array[match_cols[0]]
        collect_diagnostics = self.config.collect_retrieval_diagnostics
        query_stage_counts: list[dict[str, Any]] = []
        if collect_diagnostics:
            for query_index, query_spectrum in enumerate(query_spectra):
                query_stage_counts.append(
                    {
                        "query_id": str(
                            query_spectrum.get("id", f"query_{query_index}")
                        ),
                        "target": _empty_search_pair_counts(n_effective_targets),
                        "decoy": _empty_search_pair_counts(n_effective_decoys),
                    }
                )
            if prefilter_pair_rows is None or prefilter_pair_cols is None:
                for query_counts in query_stage_counts:
                    for category in ("target", "decoy"):
                        stage_counts = query_counts[category]
                        stage_counts["prefilter_pairs"] = stage_counts[
                            "reference_pairs_total"
                        ]
                        stage_counts["scored_pairs"] = stage_counts[
                            "reference_pairs_total"
                        ]
            else:
                pair_rows = prefilter_pair_rows
                pair_cols = prefilter_pair_cols
                pair_classes = effective_decoy_mask[pair_rows].astype(np.intp)
                pair_groups = pair_cols * 2 + pair_classes
                prefilter_group_count = np.bincount(
                    pair_groups, minlength=n_queries * 2
                )
                pair_eligible: np.ndarray
                if prefilter_eligible is None:
                    pair_eligible = np.ones(pair_rows.size, dtype=bool)
                else:
                    pair_eligible = np.asarray(
                        prefilter_eligible[pair_rows, pair_cols], dtype=bool
                    )
                scored_pair_rows = pair_rows[pair_eligible]
                scored_pair_cols = pair_cols[pair_eligible]
                scored_pair_classes = pair_classes[pair_eligible]
                scored_pair_groups = scored_pair_cols * 2 + scored_pair_classes
                scored_group_count = np.bincount(
                    scored_pair_groups, minlength=n_queries * 2
                )
                pair_scores = numeric_scores[scored_pair_rows, scored_pair_cols]
                pair_matches = matches_count[scored_pair_rows, scored_pair_cols]
                score_pass = pair_scores >= cutoff
                match_pass = score_pass & (
                    pair_matches >= self.config.min_matched_peaks
                )
                score_group_count = np.bincount(
                    scored_pair_groups[score_pass], minlength=n_queries * 2
                )
                match_group_count = np.bincount(
                    scored_pair_groups[match_pass], minlength=n_queries * 2
                )
                class_score_histograms: dict[str, np.ndarray] = {}
                class_score_exceptions: dict[str, dict[str, np.ndarray]] = {}
                query_edges = np.arange(n_queries + 1, dtype=np.float64)
                finite_scores = np.isfinite(pair_scores)
                in_range_scores = (
                    finite_scores & (pair_scores >= 0.0) & (pair_scores <= 1.0)
                )
                for class_index, category in enumerate(("target", "decoy")):
                    class_mask = scored_pair_classes == class_index
                    class_score_histograms[category] = np.histogram2d(
                        scored_pair_cols[class_mask & in_range_scores].astype(
                            np.float64
                        ),
                        pair_scores[class_mask & in_range_scores],
                        bins=(query_edges, _SCORE_HISTOGRAM_EDGES),
                    )[0].astype(np.int64)
                    class_score_exceptions[category] = {
                        "below_range": np.bincount(
                            scored_pair_cols[
                                class_mask & finite_scores & (pair_scores < 0.0)
                            ],
                            minlength=n_queries,
                        ),
                        "above_range": np.bincount(
                            scored_pair_cols[
                                class_mask & finite_scores & (pair_scores > 1.0)
                            ],
                            minlength=n_queries,
                        ),
                        "nonfinite": np.bincount(
                            scored_pair_cols[class_mask & ~finite_scores],
                            minlength=n_queries,
                        ),
                    }
                for query_index, query_counts in enumerate(query_stage_counts):
                    for class_index, category in enumerate(("target", "decoy")):
                        group_index = query_index * 2 + class_index
                        stage_counts = query_counts[category]
                        stage_counts["score_distribution"] = {
                            "bin_edges": [
                                float(edge) for edge in _SCORE_HISTOGRAM_EDGES
                            ],
                            "counts": [
                                int(count)
                                for count in class_score_histograms[category][
                                    query_index
                                ]
                            ],
                            **{
                                field_name: int(values[query_index])
                                for field_name, values in class_score_exceptions[
                                    category
                                ].items()
                            },
                        }
                        stage_counts["prefilter_pairs"] = int(
                            prefilter_group_count[group_index]
                        )
                        stage_counts["scored_pairs"] = int(
                            scored_group_count[group_index]
                        )
                        stage_counts["score_threshold_pass_pairs"] = int(
                            score_group_count[group_index]
                        )
                        stage_counts["matched_peak_pass_pairs"] = int(
                            match_group_count[group_index]
                        )

        # Iterate per query to apply top_n filtering
        # Note: Filtering is vectorized per query column
        reference_metadata_cache: dict[str, dict[str, Any]] = {}
        for i in range(n_queries):
            query_scores = numeric_scores[:, i]
            query_matches = matches_count[:, i]
            if collect_diagnostics and (
                prefilter_pair_rows is None or prefilter_pair_cols is None
            ):
                for category, class_mask in (
                    ("target", ~effective_decoy_mask),
                    ("decoy", effective_decoy_mask),
                ):
                    scored_class_mask = class_mask
                    if prefilter_eligible is not None:
                        scored_class_mask = class_mask & prefilter_eligible[:, i]
                    scores_for_class = query_scores[scored_class_mask]
                    matches_for_class = query_matches[scored_class_mask]
                    score_pass = scores_for_class >= cutoff
                    match_pass = score_pass & (
                        matches_for_class >= self.config.min_matched_peaks
                    )
                    stage_counts = query_stage_counts[i][category]
                    stage_counts["scored_pairs"] = int(
                        np.count_nonzero(scored_class_mask)
                    )
                    stage_counts["score_threshold_pass_pairs"] = int(
                        np.count_nonzero(score_pass)
                    )
                    stage_counts["matched_peak_pass_pairs"] = int(
                        np.count_nonzero(match_pass)
                    )
                    stage_counts["score_distribution"] = _score_distribution(
                        scores_for_class
                    )

            # 1. Score threshold mask
            mask = query_scores >= cutoff
            if prefilter_eligible is not None:
                mask &= prefilter_eligible[:, i]

            # 2. Match count threshold mask (if applicable)
            if self.config.min_matched_peaks > 0:
                mask &= query_matches >= self.config.min_matched_peaks
            valid_indices = np.where(mask)[0]

            if valid_indices.size == 0:
                continue

            valid_scores = query_scores[valid_indices]
            valid_reference_ids = np.array(
                [str(all_references[index].get("id")) for index in valid_indices]
            )

            # Stable tie-break by acquisition record ID, independent of store order.
            sorted_idx_rel = np.lexsort((valid_reference_ids, -valid_scores))

            final_indices = valid_indices[sorted_idx_rel]
            query_results: List[SearchResult] = []
            # Candidate dict identity -> reference position, kept outside the
            # public result schema for assignment reconstruction.
            reference_indices: dict[int, int] = {}

            # Extract Metadata
            q = query_spectra[i]
            q_id = str(q.get("id", f"query_{i}"))
            q_mz = q.get("precursor_mz")
            q_mz_val = float(q_mz) if q_mz is not None else None
            q_polarity = _spectrum_polarity_state(q)

            for idx in final_indices:
                ref = all_references[idx]
                diagnostic_class = (
                    "decoy" if bool(effective_decoy_mask[idx]) else "target"
                )

                # --- Polarity-mode compatibility gate ---
                ref_polarity = _spectrum_polarity_state(ref)
                if not _polarity_states_compatible(ref_polarity, q_polarity):
                    continue
                if collect_diagnostics:
                    query_stage_counts[i][diagnostic_class][
                        "polarity_compatible_pairs"
                    ] += 1

                # --- Retention time filtering ---
                tolerance_seconds = self.config.rt_tolerance_seconds
                if tolerance_seconds is not None:
                    query_retention_time_seconds = get_retention_time_seconds(q)
                    reference_retention_time_seconds = get_retention_time_seconds(ref)
                    if (
                        query_retention_time_seconds is not None
                        and reference_retention_time_seconds is not None
                    ):
                        if (
                            abs(
                                query_retention_time_seconds
                                - reference_retention_time_seconds
                            )
                            > tolerance_seconds
                        ):
                            continue
                if collect_diagnostics:
                    query_stage_counts[i][diagnostic_class]["rt_eligible_pairs"] += 1

                score_val = float(numeric_scores[idx, i])
                match_val = int(matches_count[idx, i])

                ref_mz = ref.get("precursor_mz")
                ref_mz_val = float(ref_mz) if ref_mz is not None else None

                is_decoy = bool(effective_decoy_mask[idx])
                reference_id = str(ref.get("id"))

                # The metadata conversion is per reference, not per hit: a
                # library spectrum that matches many queries would otherwise be
                # re-serialized for every one of them. Cache the converted dict
                # and hand each hit its own shallow copy, so callers still own
                # their row without the repeated deep conversion.
                converted_metadata = reference_metadata_cache.get(reference_id)
                if converted_metadata is None:
                    converted_metadata = _reference_metadata(ref)
                    reference_metadata_cache[reference_id] = converted_metadata

                query_results.append(
                    {
                        "query_id": q_id,
                        "query_precursor_mz": q_mz_val,
                        "reference_id": str(ref.get("id")),
                        "reference_name": str(
                            ref.get("compound_name") or ref.get("name")
                        ),
                        "reference_precursor_mz": ref_mz_val,
                        "score": score_val,
                        "matched_peaks": match_val,
                        "smiles": str(ref.get("smiles")) if ref.get("smiles") else None,
                        "inchikey": str(ref.get("inchikey"))
                        if ref.get("inchikey")
                        else None,
                        "reference_metadata": dict(converted_metadata),
                        "is_decoy": is_decoy,
                        "q_value": 1.0,  # Will be updated by FDR calculation
                        "p_value": None,  # Will be updated by empirical p-value calculation
                        "annotation_tier": None,
                        "structural_similarity": None,
                        "mass_error_ppm": None,
                        "score_breakdown": None,
                        "search_domain": domain,
                        "similarity_algorithm": self.config.algorithm,
                        "peak_assignments": None,
                    }
                )
                reference_indices[id(query_results[-1])] = int(idx)

            # Ineligible high-scoring references must not consume result slots.
            selected_results = query_results[:top_n]
            self._attach_peak_assignments(
                selected_results,
                query_spectra,
                all_references,
                query_index=i,
                reference_indices=reference_indices,
            )
            results.extend(selected_results)
            if collect_diagnostics:
                for candidate in query_results:
                    category = "decoy" if candidate["is_decoy"] else "target"
                    query_stage_counts[i][category]["eligible_before_top_n"] += 1
                for candidate in selected_results:
                    category = "decoy" if candidate["is_decoy"] else "target"
                    query_stage_counts[i][category]["returned_by_search"] += 1

        if collect_diagnostics:
            diagnostic_queries: dict[str, dict[str, Any]] = {}
            for index, query_counts in enumerate(query_stage_counts):
                query_id = query_counts["query_id"]
                key = query_id
                if key in diagnostic_queries:
                    key = f"{query_id}#duplicate_{index}"
                diagnostic_queries[key] = query_counts
            self._retrieval_diagnostics = _summarize_search_queries(
                self.config.algorithm,
                candidate_generation,
                diagnostic_queries,
            )
            if self._scoring_failures:
                self._retrieval_diagnostics["scoring_failures"] = dict(
                    self._scoring_failures
                )

        if include_decoys:
            self._record_decoy_diagnostics(
                numeric_scores=numeric_scores,
                matches_count=matches_count,
                decoy_mask=effective_decoy_mask,
                cutoff=cutoff,
                scored_pairs=(
                    (prefilter_pair_rows, prefilter_pair_cols)
                    if prefilter_pair_rows is not None
                    and prefilter_pair_cols is not None
                    else None
                ),
                eligible_mask=prefilter_eligible,
            )

        return results

    def _score_classical_pairs(
        self,
        all_references: List[Spectrum],
        query_spectra: List[Spectrum],
        rows: np.ndarray,
        columns: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Score classical candidate pairs with matchms, skipping undefined ones.

        A non-empty spectrum with no positive finite intensity or non-finite
        m/z/intensity is scientifically undefined for cosine scoring. Modified
        cosine also requires a valid positive finite precursor m/z on both
        spectra; missing or invalid precursor metadata is undefined for that
        scorer rather than crashing matchms. Such pairs are counted, logged,
        flagged as ``<algorithm>_undefined_pairs``, and left unscored (eligible
        mask false) rather than written as a computed zero. Empty spectra keep
        matchms' historical zero/zero result.
        """
        scores = np.zeros(
            (len(all_references), len(query_spectra)),
            dtype=self.similarity_function.score_datatype,
        )
        eligible = np.zeros((len(all_references), len(query_spectra)), dtype=bool)
        reference_reasons: dict[int, str | None] = {}
        query_reasons: dict[int, str | None] = {}
        reference_errors: dict[int, str] = {}
        query_errors: dict[int, str] = {}
        reasons: dict[str, int] = {}
        keep_positions: list[int] = []
        failures = 0

        require_valid_precursor = self.config.algorithm == "modified_cosine"

        def reason_for(
            cache: dict[int, str | None],
            errors: dict[int, str],
            index: int,
            spectra: List[Spectrum],
        ) -> str | None:
            if index not in cache:
                reason = _classical_spectrum_undefined_reason(
                    spectra[index],
                    require_valid_precursor=require_valid_precursor,
                )
                cache[index] = reason
                if reason is not None:
                    errors[index] = reason
            return cache[index]

        for position in range(int(rows.size)):
            reference_index = int(rows[position])
            query_index = int(columns[position])
            reference_reason = reason_for(
                reference_reasons, reference_errors, reference_index, all_references
            )
            query_reason = reason_for(
                query_reasons, query_errors, query_index, query_spectra
            )
            if reference_reason is None and query_reason is None:
                keep_positions.append(position)
                continue
            failures += 1
            reason = reference_reason or query_reason
            assert reason is not None
            reasons[reason] = reasons.get(reason, 0) + 1

        if failures:
            keep_array = np.asarray(keep_positions, dtype=np.intp)
            score_rows = rows[keep_array]
            score_cols = columns[keep_array]
        else:
            score_rows = rows
            score_cols = columns

        if score_rows.size:
            if hasattr(self.similarity_function, "sparse_array"):
                scored = self.similarity_function.sparse_array(
                    all_references,
                    query_spectra,
                    score_rows,
                    score_cols,
                    is_symmetric=False,
                    progress_bar=False,
                )
            else:
                scored = np.zeros(score_rows.size, dtype=scores.dtype)
                for position, (reference_index, query_index) in enumerate(
                    zip(score_rows, score_cols)
                ):
                    scored[position] = self.similarity_function.pair(
                        all_references[int(reference_index)],
                        query_spectra[int(query_index)],
                    )
            scores[score_rows, score_cols] = scored
            eligible[score_rows, score_cols] = True

        if failures:
            self._undefined_scoring_reference_keys = {
                id(all_references[index]) for index in reference_errors
            }
            self._undefined_scoring_query_keys = {
                id(query_spectra[index]) for index in query_errors
            }
            self._scoring_failures = {
                "algorithm": self.config.algorithm,
                "candidate_pairs": int(rows.size),
                "undefined_pairs": int(failures),
                "undefined_reference_spectra": len(reference_errors),
                "undefined_query_spectra": len(query_errors),
                "reasons": reasons,
                "tolerance_da": self.config.ms2_tolerance,
            }
            flag = f"{self.config.algorithm}_undefined_pairs"
            if flag not in self._degraded_flags:
                self._degraded_flags.append(flag)
            logger.warning(
                "Similarity scoring was undefined for %d of %d candidate pairs "
                "(%d reference spectra, %d query spectra); those pairs are "
                "unscored, not zero. Reasons: %s",
                failures,
                rows.size,
                len(reference_errors),
                len(query_errors),
                reasons,
            )
        return scores, eligible

    def _prepare_entropy_spectrum(self, spectrum: Spectrum):
        """Prepare one spectrum with the configured, explicitly recorded filters."""
        scorer: _SpectralEntropyScorer = self.similarity_function
        peaks = np.asarray(spectrum.peaks.to_numpy, dtype=np.float64)
        return prepare_spectrum(
            peaks[:, 0],
            peaks[:, 1],
            weighted=scorer.weighted,
            noise_threshold=scorer.noise_threshold,
        )

    def _score_entropy_pairs(
        self,
        all_references: List[Spectrum],
        query_spectra: List[Spectrum],
        rows: np.ndarray,
        columns: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Score the declared candidate pairs with equation (2)/(3).

        Each spectrum is prepared once per search. A pair whose spectrum is
        scientifically undefined (no positive intensity, non-finite m/z or
        intensity) is counted and left unscored; it is never written as a
        computed 0.0 similarity. The caller also records the eligible-pair mask,
        so unscored cells cannot become results even with both gates disabled.
        """
        scorer: _SpectralEntropyScorer = self.similarity_function
        scores = np.zeros(
            (len(all_references), len(query_spectra)), dtype=scorer.score_datatype
        )
        eligible = np.zeros((len(all_references), len(query_spectra)), dtype=bool)
        prepared_references: dict[int, Any] = {}
        prepared_queries: dict[int, Any] = {}
        reference_errors: dict[int, str] = {}
        query_errors: dict[int, str] = {}

        def prepare(
            cache: dict[int, Any], errors: dict[int, str], index: int, spectrum: Any
        ) -> Any:
            if index in errors:
                raise SpectralEntropyUndefined(errors[index])
            if index not in cache:
                try:
                    cache[index] = self._prepare_entropy_spectrum(spectrum)
                except (SpectralEntropyUndefined, ValueError) as exc:
                    errors[index] = str(exc)
                    raise SpectralEntropyUndefined(str(exc)) from exc
            return cache[index]

        failures = 0
        reasons: dict[str, int] = {}
        for reference_index, query_index in zip(rows, columns):
            try:
                reference = prepare(
                    prepared_references,
                    reference_errors,
                    int(reference_index),
                    all_references[int(reference_index)],
                )
                query = prepare(
                    prepared_queries,
                    query_errors,
                    int(query_index),
                    query_spectra[int(query_index)],
                )
                similarity, matched_peaks = _entropy_score_prepared(
                    reference,
                    query,
                    tolerance_da=scorer.tolerance,
                )
            except SpectralEntropyUndefined as exc:
                failures += 1
                reason = str(exc)
                reasons[reason] = reasons.get(reason, 0) + 1
                continue
            scores[int(reference_index), int(query_index)] = (
                similarity,
                matched_peaks,
            )
            eligible[int(reference_index), int(query_index)] = True

        self._undefined_scoring_reference_keys = {
            id(all_references[index]) for index in reference_errors
        }
        self._undefined_scoring_query_keys = {
            id(query_spectra[index]) for index in query_errors
        }
        self._scoring_failures = {
            "algorithm": self.config.algorithm,
            "candidate_pairs": int(rows.size),
            "undefined_pairs": int(failures),
            "undefined_reference_spectra": len(reference_errors),
            "undefined_query_spectra": len(query_errors),
            "reasons": reasons,
            "tolerance_da": scorer.tolerance,
            "weighted": scorer.weighted,
            "noise_threshold": scorer.noise_threshold,
        }
        if failures:
            flag = "spectral_entropy_undefined_pairs"
            if flag not in self._degraded_flags:
                self._degraded_flags.append(flag)
            logger.warning(
                "Spectral entropy was undefined for %d of %d candidate pairs "
                "(%d reference spectra, %d query spectra); those pairs are "
                "unscored, not zero. Reasons: %s",
                failures,
                rows.size,
                len(reference_errors),
                len(query_errors),
                reasons,
            )
        return scores, eligible

    def _attach_peak_assignments(
        self,
        selected_results: List[SearchResult],
        query_spectra: List[Spectrum],
        all_references: List[Spectrum],
        *,
        query_index: int,
        reference_indices: dict[int, int],
    ) -> None:
        """Attach assignments for the bounded retained top results of one query.

        Only the first ``peak_assignment_top_n`` results in each per-query
        (and per-streamed-chunk) ranking are materialised. Because a globally
        retained top result is necessarily in its own chunk's top set, this
        bound still covers every result a bounded top-N export can keep.
        Every result receives an explicit state: assignments, unavailable, or
        not generated. No pairing is invented when the scorer cannot be
        reconstructed.
        """
        limit = self.config.peak_assignment_top_n
        query = query_spectra[query_index]
        for rank, candidate in enumerate(selected_results):
            reference_index = reference_indices.get(id(candidate))
            if limit == 0 or rank >= limit:
                candidate["peak_assignments"] = {
                    "status": "not_generated",
                    "reason": (
                        "peak_assignment_top_n=0 disables assignment generation"
                        if limit == 0
                        else f"rank {rank + 1} exceeds peak_assignment_top_n={limit}"
                    ),
                }
                continue
            if reference_index is None:
                candidate["peak_assignments"] = {
                    "status": "unavailable",
                    "reason": "result has no reference position",
                }
                continue
            reference = all_references[int(reference_index)]
            if self.config.algorithm == "spectral_entropy":
                candidate["peak_assignments"] = self._entropy_assignment_payload(
                    reference, query, candidate
                )
            else:
                candidate["peak_assignments"] = self._greedy_assignment_payload(
                    reference, query, candidate
                )

    def _greedy_assignment_payload(
        self,
        reference: Spectrum,
        query: Spectrum,
        candidate: SearchResult,
    ) -> dict[str, Any]:
        """Rebuild and verify the greedy cosine/modified-cosine assignments."""
        from MassFlow.peak_assignment import AssignmentUnavailable, greedy_assignments

        try:
            assignments = greedy_assignments(self.similarity_function, reference, query)
        except AssignmentUnavailable as exc:
            return {
                "status": "unavailable",
                "algorithm": self.config.algorithm,
                "reason": str(exc),
            }
        if not (
            math.isclose(
                assignments.score,
                float(candidate["score"]),
                rel_tol=1e-9,
                abs_tol=1e-12,
            )
            and assignments.matches == int(candidate["matched_peaks"])
        ):
            return {
                "status": "unavailable",
                "algorithm": self.config.algorithm,
                "reason": (
                    "reconstructed assignments do not reproduce the reported "
                    "score and matched-peak count"
                ),
            }
        return {
            "status": "available",
            "algorithm": self.config.algorithm,
            "query_id": str(candidate["query_id"]),
            "reference_id": str(candidate["reference_id"]),
            "search_domain": self.config.effective_search_domain,
            "matching": "greedy_descending_intensity_product",
            "tolerance_da": assignments.tolerance,
            "mz_power": assignments.mz_power,
            "intensity_power": assignments.intensity_power,
            "precursor_shift_da": assignments.shift,
            "matched_peaks": assignments.matches,
            "reported_score": float(candidate["score"]),
            "reconstructed_score": assignments.score,
            "score_reproduced": True,
            "assignments": [
                {
                    "reference_peak_index": assignment.reference_index,
                    "query_peak_index": assignment.query_index,
                    "reference_mz": assignment.reference_mz,
                    "query_mz": assignment.query_mz,
                    "reference_intensity": assignment.reference_intensity,
                    "query_intensity": assignment.query_intensity,
                    "shifted": assignment.shifted,
                    "applied_precursor_shift_da": (
                        assignments.shift if assignment.shifted else 0.0
                    ),
                    "mz_residual_da": assignment.mz_residual,
                    "score_contribution": assignment.contribution,
                }
                for assignment in assignments.assignments
            ],
            "unmatched_reference_peak_indices": list(
                assignments.unmatched_reference_indices
            ),
            "unmatched_query_peak_indices": list(assignments.unmatched_query_indices),
            "explained_intensity_reference": assignments.explained_intensity_reference,
            "explained_intensity_query": assignments.explained_intensity_query,
        }

    def _entropy_assignment_payload(
        self,
        reference: Spectrum,
        query: Spectrum,
        candidate: SearchResult,
    ) -> dict[str, Any]:
        """Recompute and verify the deterministic entropy peak assignments."""
        scorer: _SpectralEntropyScorer = self.similarity_function
        try:
            prepared_reference = self._prepare_entropy_spectrum(reference)
            prepared_query = self._prepare_entropy_spectrum(query)
            result = entropy_similarity_prepared(
                prepared_reference,
                prepared_query,
                tolerance_da=scorer.tolerance,
            )
        except (SpectralEntropyUndefined, ValueError) as exc:
            return {
                "status": "unavailable",
                "algorithm": "spectral_entropy",
                "reason": str(exc),
            }
        if not (
            math.isclose(
                result["similarity"],
                float(candidate["score"]),
                rel_tol=1e-9,
                abs_tol=1e-12,
            )
            and result["matched_peaks"] == int(candidate["matched_peaks"])
        ):
            return {
                "status": "unavailable",
                "algorithm": "spectral_entropy",
                "reason": (
                    "recomputed assignments do not reproduce the reported "
                    "score and matched-peak count"
                ),
            }
        return {
            "status": "available",
            "algorithm": "spectral_entropy",
            "query_id": str(candidate["query_id"]),
            "reference_id": str(candidate["reference_id"]),
            "search_domain": self.config.effective_search_domain,
            "matching": "deterministic_one_to_one_sorted",
            "tolerance_da": scorer.tolerance,
            "weighted": scorer.weighted,
            "noise_threshold": scorer.noise_threshold,
            "precursor_shift_da": 0.0,
            "matched_peaks": result["matched_peaks"],
            "reported_score": float(candidate["score"]),
            "reconstructed_score": result["similarity_unclipped"],
            "score_reproduced": True,
            "entropy_reference": result["entropy_reference"],
            "entropy_query": result["entropy_query"],
            "weight_reference": result["weight_reference"],
            "weight_query": result["weight_query"],
            "assignments": [
                {
                    "reference_peak_index": assignment.reference_index,
                    "query_peak_index": assignment.query_index,
                    "reference_mz": assignment.reference_mz,
                    "query_mz": assignment.query_mz,
                    "reference_intensity": assignment.reference_intensity,
                    "query_intensity": assignment.query_intensity,
                    "reference_weighted_intensity": (
                        assignment.reference_weighted_intensity
                    ),
                    "query_weighted_intensity": assignment.query_weighted_intensity,
                    "shifted": False,
                    "applied_precursor_shift_da": 0.0,
                    "mz_residual_da": assignment.mz_residual,
                    "score_contribution": assignment.contribution,
                }
                for assignment in result["assignments"]
            ],
            "unmatched_reference_peak_indices": list(
                result["unmatched_reference_indices"]
            ),
            "unmatched_query_peak_indices": list(result["unmatched_query_indices"]),
            "explained_intensity_reference": result["explained_intensity_reference"],
            "explained_intensity_query": result["explained_intensity_query"],
        }

    def _record_decoy_diagnostics(
        self,
        numeric_scores: np.ndarray,
        matches_count: np.ndarray,
        decoy_mask: np.ndarray,
        cutoff: float,
        scored_pairs: tuple[np.ndarray, np.ndarray] | None = None,
        eligible_mask: np.ndarray | None = None,
    ) -> None:
        """Record how far the decoy side of the last search got.

        The decoy side is scored exactly like the target side and then passes
        through the same score / matched-peak / adduct / RT gates. When no decoy
        hit remains after final ranking, the target-decoy competition has an
        empty null: q-values fall back to the legacy ``1/N`` rank diagnostic and
        the run is reported as degraded (``decoy_null_empty``, with
        ``fdr_uncalibrated`` in the workflow). This recorder keeps the pair and
        gate counts; ``_finalize_decoy_diagnostics`` adds ``n_decoy_hits`` and
        ``decoy_null_empty`` after ranking. Recording *why* — decoys scored but
        below the gates, versus decoys never scored — is what makes the
        zero-decoy-hit report diagnosable instead of mysterious.

        ``eligible_mask`` marks pairs that were actually scored. Unscored
        cells are zero-filled in the dense score matrix but are not computed
        zero scores; excluding them keeps undefined-pair counts and score
        summaries separate from valid zeros.
        """
        n_decoy_refs = int(np.count_nonzero(decoy_mask))
        if n_decoy_refs <= 0:
            return

        if scored_pairs is None:
            if eligible_mask is None:
                # Full scoring: every reference x query cell was scored.
                decoy_scores = numeric_scores[decoy_mask].astype(np.float64)
                decoy_matches = matches_count[decoy_mask]
            else:
                eligible_decoy_cells = decoy_mask[:, None] & np.asarray(
                    eligible_mask, dtype=bool
                )
                decoy_scores = numeric_scores[eligible_decoy_cells].astype(np.float64)
                decoy_matches = matches_count[eligible_decoy_cells]
        else:
            # Prefiltered scoring: only these (reference, query) cells were
            # scored; the rest of the dense array is zero-filled, not scored.
            pair_rows, pair_cols = scored_pairs
            is_decoy_pair = decoy_mask[pair_rows]
            decoy_rows = pair_rows[is_decoy_pair]
            decoy_cols = pair_cols[is_decoy_pair]
            if eligible_mask is not None:
                keep = np.asarray(eligible_mask[decoy_rows, decoy_cols], dtype=bool)
                decoy_rows = decoy_rows[keep]
                decoy_cols = decoy_cols[keep]
            decoy_scores = numeric_scores[decoy_rows, decoy_cols].astype(np.float64)
            decoy_matches = matches_count[decoy_rows, decoy_cols]
        above_score = decoy_scores >= cutoff
        if self.config.min_matched_peaks > 0:
            qualified = above_score & (decoy_matches >= self.config.min_matched_peaks)
        else:
            qualified = above_score

        diagnostics: dict[str, Any] = {
            "n_decoy_pairs_scored": int(decoy_scores.size),
            "n_decoy_scores_above_min_score": int(np.count_nonzero(above_score)),
        }
        if decoy_scores.size:
            best_flat = int(np.argmax(decoy_scores))
            diagnostics["best_decoy_score"] = float(decoy_scores.reshape(-1)[best_flat])
            diagnostics["n_decoy_scores_above_gates"] = int(np.count_nonzero(qualified))
        else:
            diagnostics["best_decoy_score"] = float("nan")
            diagnostics["n_decoy_scores_above_gates"] = 0
        self._decoy_diagnostics = diagnostics

    def batch_score(
        self,
        query_spectra: List[Spectrum],
        reference_spectra: List[Spectrum],
    ) -> np.ndarray:
        """Score pre-formed query--reference pairs in batch.

        Classical engines have no dedicated batch primitive, so each pair
        is scored individually via ``search()``.  This method exists to
        satisfy the uniform interface expected by meta-engines
        (consensus, cascade).
        """
        if len(query_spectra) != len(reference_spectra):
            raise ValueError(
                f"query_spectra and reference_spectra must have the same length; "
                f"got {len(query_spectra)} vs {len(reference_spectra)}"
            )
        self._degraded_flags = []
        self._decoy_diagnostics = {}
        self._retrieval_diagnostics = {}
        self._scoring_failures = {}
        self._scoring_candidate_pairs = 0
        self._undefined_scoring_reference_keys = set()
        self._undefined_scoring_query_keys = set()
        scores = np.full(len(query_spectra), np.nan, dtype=np.float64)
        combined_flags: list[str] = []
        failure_records: list[dict[str, Any]] = []
        total_candidate_pairs = 0
        undefined_reference_keys: set[int] = set()
        undefined_query_keys: set[int] = set()
        for i, (q, r) in enumerate(zip(query_spectra, reference_spectra)):
            results = self.search(
                query_spectra=[q],
                reference_spectra=[r],
                min_score=-1.0,
                top_n=1,
                include_decoys=False,
            )
            if results:
                scores[i] = float(results[0]["score"])
            total_candidate_pairs += int(getattr(self, "_scoring_candidate_pairs", 0))
            for flag in self.degraded_mode_flags:
                if flag not in combined_flags:
                    combined_flags.append(flag)
            scoring_failures = dict(getattr(self, "_scoring_failures", {}) or {})
            if scoring_failures:
                failure_records.append(scoring_failures)
                undefined_reference_keys.update(
                    getattr(self, "_undefined_scoring_reference_keys", set()) or set()
                )
                undefined_query_keys.update(
                    getattr(self, "_undefined_scoring_query_keys", set()) or set()
                )
        self._degraded_flags = combined_flags
        merged_failures: dict[str, Any] = {}
        if failure_records:
            merged_failures = _combine_scoring_failure_summaries(
                failure_records,
                candidate_pairs=total_candidate_pairs,
                undefined_reference_spectra=len(undefined_reference_keys),
                undefined_query_spectra=len(undefined_query_keys),
            )
            self._scoring_failures = merged_failures
            self._undefined_scoring_reference_keys = undefined_reference_keys
            self._undefined_scoring_query_keys = undefined_query_keys
        else:
            self._scoring_failures = {}
            self._undefined_scoring_reference_keys = set()
            self._undefined_scoring_query_keys = set()
        if self.config.collect_retrieval_diagnostics and merged_failures:
            self._retrieval_diagnostics["scoring_failures"] = dict(merged_failures)
        return scores

    def load_model(self, model_path: str | Path) -> None:
        """No-op: classical engines have no trainable model weights.

        Exists for interface uniformity with ``MLEngineProtocol`` so that
        meta-engines (consensus, cascade) can call ``load_model`` on any
        sub-engine without type-checking.
        """
        logger.debug(
            "Classical engine '%s' does not use external model weights; "
            "ignoring load_model('%s').",
            self.config.algorithm,
            model_path,
        )


# =============================================================================
# Machine-learning similarity engines (require the ``[ml]`` extra)
# =============================================================================
#
# These engines leverage PyTorch, Gensim, Spec2Vec, and MS2DeepScore to provide
# deep-learning and vector-based spectral similarity scoring. They all expose a
# ``.search()`` method that returns the same ``List[SearchResult]`` type as the
# classical ``SimilarityEngine``, so downstream pipelines interact with them
# identically whether the ml extra is installed or not.
#
# When called without the required libraries, each engine raises a clear
# ``RuntimeError`` directing the user to install ``massflow-msms[ml]``.


def _sub_engine_config(
    parent: SimilarityConfig,
    algorithm: str,
    **overrides: Any,
) -> SimilarityConfig:
    """Build a sub-engine config inheriting tolerances and remote ML settings.

    Meta-engines (consensus, cascade, router) construct child configs for
    their sub-engines.  This helper forwards the tolerances, thresholds, and
    — critically for the massflow-ml satellite boundary — the remote
    ``ml_endpoints`` and circuit-breaker settings, so a remote Spec2Vec/
    MS2DeepScore endpoint configured at the top level is also used inside
    meta-engines.

    Parameters
    ----------
    parent : SimilarityConfig
        The top-level configuration to inherit from.
    algorithm : str
        Algorithm name for the sub-engine.
    **overrides
        Fields to override on the sub-config.

    Returns
    -------
    SimilarityConfig
        Sub-engine configuration.
    """
    fields: dict[str, Any] = dict(
        algorithm=algorithm,
        ms1_tolerance=parent.ms1_tolerance,
        ms2_tolerance=parent.ms2_tolerance,
        resolution_ppm=parent.resolution_ppm,
        min_score=parent.min_score,
        min_matched_peaks=parent.min_matched_peaks,
        rt_tolerance=parent.rt_tolerance,
        rt_tolerance_unit=parent.rt_tolerance_unit,
        ml_endpoints=parent.ml_endpoints,
        ml_request_timeout_seconds=parent.ml_request_timeout_seconds,
        ml_circuit_breaker_threshold=parent.ml_circuit_breaker_threshold,
        ml_circuit_breaker_cooldown_seconds=parent.ml_circuit_breaker_cooldown_seconds,
    )
    fields.update(overrides)
    return SimilarityConfig(**fields)


class _MLEngineBase(MLEngineProtocol):
    """Base class for ML-based similarity scoring engines.

    Implements the ``MLEngineProtocol`` contract so that any subclass can
    be registered as a ``massflow.similarity_engines`` entry point and
    discovered by ``get_similarity_engine()`` at runtime.

    Subclasses must implement ``_build_model()``, ``search()``,
    ``batch_score()``, and ``load_model()``.
    """

    def __init__(self, config: SimilarityConfig):
        self.config = config
        self._check_dependencies()
        self._build_model()

    def _check_dependencies(self) -> None:
        """Verify that required ML libraries are available."""
        if not _HAS_ML:
            raise RuntimeError(_ML_INSTALL_MSG)

    def _build_model(self) -> None:
        """Build or load the underlying ML model. Override in subclasses."""

    def search(
        self,
        query_spectra: List[Spectrum],
        reference_spectra: Iterable[Spectrum],
        min_score: float | None = None,
        top_n: int | None = None,
        include_decoys: bool = True,
        ref_precursor_mzs: np.ndarray | None = None,
        ref_is_decoy: np.ndarray | None = None,
        decoy_min_relative_intensity: float | None = None,
        decoy_mz_shift_da: float | None = None,
    ) -> List[SearchResult]:
        """Run similarity search. Override in subclasses."""
        raise NotImplementedError("Subclasses must implement search()")

    def batch_score(
        self,
        query_spectra: List[Spectrum],
        reference_spectra: List[Spectrum],
    ) -> np.ndarray:
        """Score pre-formed query--reference pairs in batch.

        Default implementation delegates to ``search()`` with a
        single-query / single-reference call per pair.  Subclasses that
        can perform true vectorised batch scoring SHOULD override this.
        """
        if len(query_spectra) != len(reference_spectra):
            raise ValueError(
                f"query_spectra and reference_spectra must have the same length; "
                f"got {len(query_spectra)} vs {len(reference_spectra)}"
            )
        scores = np.full(len(query_spectra), np.nan, dtype=np.float64)
        combined_flags: list[str] = []
        if hasattr(self, "_degraded_flags"):
            self._degraded_flags = []
        for i, (q, r) in enumerate(zip(query_spectra, reference_spectra)):
            results = self.search(
                query_spectra=[q],
                reference_spectra=[r],
                min_score=-1.0,
                top_n=1,
                include_decoys=False,
            )
            if results:
                scores[i] = float(results[0]["score"])
            _extend_degraded_flags(combined_flags, self)
        if hasattr(self, "_degraded_flags"):
            self._degraded_flags = combined_flags
        return scores

    def load_model(self, model_path: str | Path) -> None:
        """Load pre-trained model weights from disk.

        The default implementation stores the path; subclasses should
        override to perform actual model deserialization.
        """
        self._model_path = Path(model_path)
        if not self._model_path.exists():
            raise FileNotFoundError(f"Model path does not exist: {self._model_path}")


class Spec2VecEngine(_MLEngineBase):
    """Spec2Vec-based similarity scoring engine.

    Uses Gensim Word2Vec models trained on mass spectral peaks to compute
    spectrum-level embeddings and cosine similarity between embedded vectors.

    Requires: ``pip install massflow-msms[ml]``
    """

    def _build_model(self) -> None:
        """Initialize the Spec2Vec model.

        The model is loaded lazily via spec2vec's ``SpectrumDocument`` and
        ``GensimToSpec2Vec`` adapters. Actual model weights are loaded on
        first use to keep import times low.
        """
        # Placeholder for Spec2Vec model initialization.
        # Model loading is deferred to the first search() call to allow the
        # factory to return quickly.  Real implementations should load the
        # pre-trained model file here or in a lazy property.
        self._model_loaded = False

    def search(
        self,
        query_spectra: List[Spectrum],
        reference_spectra: Iterable[Spectrum],
        min_score: float | None = None,
        top_n: int | None = None,
        include_decoys: bool = True,
        ref_precursor_mzs: np.ndarray | None = None,
        ref_is_decoy: np.ndarray | None = None,
        decoy_min_relative_intensity: float | None = None,
        decoy_mz_shift_da: float | None = None,
    ) -> List[SearchResult]:
        """Run Spec2Vec similarity search.

        Raises
        ------
        RuntimeError
            If the ``[ml]`` extra is not installed.
        """
        # This is a structured stub that produces the correct interface contract.
        # Real implementations compute Spec2Vec embeddings, perform a cosine
        # similarity search, apply min_score/top_n filtering, and return
        # ``SearchResult`` dicts.
        raise RuntimeError("Spec2Vec search is not yet implemented. " + _ML_INSTALL_MSG)

    def batch_score(
        self,
        query_spectra: List[Spectrum],
        reference_spectra: List[Spectrum],
    ) -> np.ndarray:
        """Score pre-formed query--reference pairs."""
        raise RuntimeError(
            "Spec2Vec batch scoring is not yet implemented. " + _ML_INSTALL_MSG
        )

    def load_model(self, model_path: str | Path) -> None:
        """Load a pre-trained Spec2Vec model."""
        raise RuntimeError(
            "Spec2Vec model loading is not yet implemented. " + _ML_INSTALL_MSG
        )


class MS2DeepScoreEngine(_MLEngineBase):
    """MS2DeepScore-based deep learning similarity scoring engine.

    Uses a Siamese neural network (PyTorch) trained on binned mass spectra to
    predict Tanimoto-like similarity scores directly from spectral pairs.

    Requires: ``pip install massflow-msms[ml]``
    """

    def _build_model(self) -> None:
        """Initialize the MS2DeepScore model.

        The Siamese network weights are loaded from a pre-trained checkpoint.
        Model loading is deferred to the first ``search()`` call.
        """
        self._model_loaded = False

    def search(
        self,
        query_spectra: List[Spectrum],
        reference_spectra: Iterable[Spectrum],
        min_score: float | None = None,
        top_n: int | None = None,
        include_decoys: bool = True,
        ref_precursor_mzs: np.ndarray | None = None,
        ref_is_decoy: np.ndarray | None = None,
        decoy_min_relative_intensity: float | None = None,
        decoy_mz_shift_da: float | None = None,
    ) -> List[SearchResult]:
        """Run MS2DeepScore similarity search.

        Raises
        ------
        RuntimeError
            If the ``[ml]`` extra is not installed.
        """
        raise RuntimeError(
            "MS2DeepScore search is not yet implemented. " + _ML_INSTALL_MSG
        )

    def batch_score(
        self,
        query_spectra: List[Spectrum],
        reference_spectra: List[Spectrum],
    ) -> np.ndarray:
        """Score pre-formed query--reference pairs."""
        raise RuntimeError(
            "MS2DeepScore batch scoring is not yet implemented. " + _ML_INSTALL_MSG
        )

    def load_model(self, model_path: str | Path) -> None:
        """Load a pre-trained MS2DeepScore model."""
        raise RuntimeError(
            "MS2DeepScore model loading is not yet implemented. " + _ML_INSTALL_MSG
        )


class ConsensusEngine(_MLEngineBase):
    """Consensus scoring engine combining multiple similarity scores.

    Computes scores from multiple underlying engines (e.g., cosine, spec2vec,
    ms2deepscore) and produces a weighted consensus score. This is designed to
    improve annotation confidence by leveraging orthogonal scoring approaches.

    Requires: ``pip install massflow-msms[ml]``
    """

    def _check_dependencies(self) -> None:
        """Override base check: log a warning instead of raising.

        Consensus can operate with only classical sub-engines (cosine,
        modified_cosine) even when ML extras are partially missing.
        Individual sub-engine availability is handled in ``_build_model``.
        """
        if not _HAS_ML:
            logger.warning(
                "ML extras are not fully available; consensus scoring "
                "will be limited to classical sub-engines. %s",
                _ML_INSTALL_MSG,
            )

    def _build_model(self) -> None:
        """Initialize the underlying scoring engines for the consensus.

        Creates sub-engines for each algorithm listed in
        ``config.consensus_weights``.  Classical engines (cosine,
        modified_cosine) are always available; ML engines (spec2vec,
        ms2deepscore) are only instantiated when their dependencies are
        present.  Engines that fail to build are silently skipped.
        """
        self._sub_engines: dict[
            str, SimilarityEngine | _MLEngineBase | MLEngineProtocol
        ] = {}
        self._sub_weights: dict[str, float] = {}

        weights = self.config.consensus_weights

        # Meta-algorithms cannot serve as sub-engines (prevents recursion).
        _META_ALGOS = {"consensus", "cascade"}

        for algo, weight in weights.items():
            if weight <= 0:
                continue
            if algo in _META_ALGOS:
                logger.debug("Skipping meta-algorithm '%s' as sub-engine.", algo)
                continue

            sub_cfg = _sub_engine_config(
                self.config,
                algo,
                min_score=0.0,
                min_matched_peaks=0,
            )

            try:
                engine = get_similarity_engine(sub_cfg)
                self._sub_engines[algo] = engine
                self._sub_weights[algo] = weight
            except Exception:
                logger.warning(
                    "Could not initialise sub-engine '%s' for consensus scoring.",
                    algo,
                    exc_info=True,
                )

        if not self._sub_engines:
            logger.warning(
                "No sub-engines could be initialised for consensus scoring. "
                "Searches will fall back to modified_cosine."
            )
        else:
            logger.info(
                "Consensus engine initialised with sub-engines: %s",
                list(self._sub_engines.keys()),
            )

        self._model_loaded = bool(self._sub_engines)
        # Per-search degradation record: reset at the start of every search
        # and populated whenever the engine silently downgrades what it
        # computed (sub-engine failures, total fallback). The workflow reads
        # this after search() to mark the file execution as degraded.
        self._degraded_flags: list[str] = []

    @property
    def degraded_mode_flags(self) -> list[str]:
        """Degradation flags recorded by the most recent ``search()`` call.

        Values: ``consensus_subengine_failed:<algo>`` for each sub-engine
        that raised during the last search, and
        ``consensus_all_subengines_failed`` when every sub-engine failed and
        the engine fell back to modified_cosine. Degradation flags reported
        by participating sub-engines and any fallback engine (for example
        ``cosine_undefined_pairs``) are propagated unchanged.
        """
        return list(self._degraded_flags)

    # ------------------------------------------------------------------
    # Classical fallback (circuit-breaker / missing-dependency safety net)
    # ------------------------------------------------------------------

    def _get_fallback_engine(self) -> SimilarityEngine:
        """Return the classical modified_cosine fallback engine.

        Used when every consensus sub-engine is unavailable (remote ML
        service unreachable with an open circuit breaker, or heavy local
        dependencies not installed).  The orchestrator applies empirical
        p-value scoring on top of these results at the workflow level.
        """
        if not hasattr(self, "_fallback_engine"):
            fallback_cfg = _sub_engine_config(
                self.config,
                "modified_cosine",
                min_score=0.0,
                min_matched_peaks=0,
            )
            self._fallback_engine = SimilarityEngine(fallback_cfg)
        return self._fallback_engine

    def search(
        self,
        query_spectra: List[Spectrum],
        reference_spectra: Iterable[Spectrum],
        min_score: float | None = None,
        top_n: int | None = None,
        include_decoys: bool = True,
        ref_precursor_mzs: np.ndarray | None = None,
        ref_is_decoy: np.ndarray | None = None,
        decoy_min_relative_intensity: float | None = None,
        decoy_mz_shift_da: float | None = None,
    ) -> List[SearchResult]:
        """Run consensus similarity search across configured sub-engines.

        Each sub-engine scores the query-reference pairs independently.
        Results are aggregated per ``(query_id, reference_id)`` and a
        weighted-average consensus score is computed.  A pair is retained
        only when every participating (non-failed) sub-engine evaluated it,
        and at least ``consensus_min_engines`` engines participated. A pair a
        sub-engine did not evaluate (e.g. outside cosine's MS1 window) is
        ineligible: it is neither scored 0.0 nor re-weighted away.

        Parameters
        ----------
        query_spectra : List[matchms.Spectrum]
            Experimental spectra to annotate.
        reference_spectra : Iterable[matchms.Spectrum]
            Reference library spectra.
        min_score : float or None
            Override for the final consensus-score threshold.
        top_n : int or None
            Maximum hits per query after consensus aggregation.
        include_decoys : bool
            Whether sub-engines should generate and score decoys.
        ref_precursor_mzs : np.ndarray or None
            Pre-computed reference precursor m/z array (passed through).
        ref_is_decoy : np.ndarray or None
            Pre-computed reference decoy flags (passed through).
        decoy_min_relative_intensity : float or None, optional
            Decoy noise floor passed through to sub-engines that generate
            decoys (see :meth:`SimilarityEngine.search`).
        decoy_mz_shift_da : float or None, optional
            Decoy m/z jitter passed through to sub-engines that generate
            decoys.

        Returns
        -------
        List[SearchResult]
            Aggregated and weighted consensus results.
        """
        # Reset before the empty-input short-circuit so failed searches never
        # leak their degradation state into a later call.
        self._degraded_flags = []
        if not query_spectra or not reference_spectra:
            return []

        ref_list = list(reference_spectra)
        _require_reference_record_ids(ref_list, include_decoys=include_decoys)
        cutoff = min_score if min_score is not None else self.config.min_score
        min_engines = self.config.consensus_min_engines

        if not self._sub_engines:
            logger.warning(
                "Consensus has no sub-engines; falling back to modified_cosine."
            )
            self._degraded_flags.append("consensus_all_subengines_failed")
            fallback = self._get_fallback_engine()
            fallback_results = fallback.search(
                query_spectra=query_spectra,
                reference_spectra=ref_list,
                min_score=cutoff,
                top_n=top_n,
                include_decoys=include_decoys,
                ref_precursor_mzs=ref_precursor_mzs,
                ref_is_decoy=ref_is_decoy,
                decoy_min_relative_intensity=decoy_min_relative_intensity,
                decoy_mz_shift_da=decoy_mz_shift_da,
            )
            _extend_degraded_flags(self._degraded_flags, fallback)
            return fallback_results

        # ------------------------------------------------------------------
        # Phase 1: run every available sub-engine and collect raw results
        # ------------------------------------------------------------------
        # engine_results: list of (algo, weight, list of SearchResult)
        engine_results: list[tuple[str, float, list[SearchResult]]] = []
        failed_algos: list[str] = []

        for algo, engine in self._sub_engines.items():
            weight = self._sub_weights[algo]
            try:
                raw = engine.search(
                    query_spectra=query_spectra,
                    reference_spectra=ref_list,
                    min_score=0.0,  # collect all hits; filter later
                    top_n=None,
                    include_decoys=include_decoys,
                    ref_precursor_mzs=ref_precursor_mzs,
                    ref_is_decoy=ref_is_decoy,
                    decoy_min_relative_intensity=decoy_min_relative_intensity,
                    decoy_mz_shift_da=decoy_mz_shift_da,
                )
                _extend_degraded_flags(self._degraded_flags, engine)
                engine_results.append((algo, weight, raw))
                logger.debug("Sub-engine '%s' returned %d raw results.", algo, len(raw))
            except Exception as exc:
                failed_algos.append(algo)
                self._degraded_flags.append(f"consensus_subengine_failed:{algo}")
                logger.warning(
                    "Sub-engine '%s' failed during search, skipping: %s",
                    algo,
                    exc,
                )

        if not engine_results:
            if failed_algos:
                logger.warning(
                    "All consensus sub-engines failed (%s); falling back to "
                    "modified_cosine scoring.",
                    ", ".join(failed_algos),
                )
                self._degraded_flags.append("consensus_all_subengines_failed")
                fallback = self._get_fallback_engine()
                fallback_results = fallback.search(
                    query_spectra=query_spectra,
                    reference_spectra=ref_list,
                    min_score=cutoff,
                    top_n=top_n,
                    include_decoys=include_decoys,
                    ref_precursor_mzs=ref_precursor_mzs,
                    ref_is_decoy=ref_is_decoy,
                    decoy_min_relative_intensity=decoy_min_relative_intensity,
                    decoy_mz_shift_da=decoy_mz_shift_da,
                )
                _extend_degraded_flags(self._degraded_flags, fallback)
                return fallback_results
            return []

        # ------------------------------------------------------------------
        # Phase 2: aggregate by (query_id, reference_id)
        # ------------------------------------------------------------------
        # bucket[key] = {"scores": {algo: score}, "template": SearchResult}
        buckets: dict[tuple[str, str], dict] = {}

        for algo, _weight, results in engine_results:
            for res in results:
                key = (res["query_id"], res["reference_id"])
                if key not in buckets:
                    buckets[key] = {"scores": {}, "template": res}
                # Reference IDs have already been validated as acquisition keys.
                buckets[key]["scores"].setdefault(algo, []).append(res["score"])

        # ------------------------------------------------------------------
        # Phase 3: compute weighted consensus scores
        # ------------------------------------------------------------------
        aggregated: list[SearchResult] = []

        # Eligibility policy: a pair is a consensus candidate only when every
        # participating sub-engine evaluated it (a computed 0.0 counts). A
        # sub-engine that ran but did not return the pair excluded it under
        # its own gates (e.g. cosine's MS1 window, polarity, RT); that is not a
        # 0.0 similarity and must not be re-weighted away either. A sub-engine
        # that failed does not participate (see consensus_subengine_failed).
        participating = {algo for algo, _weight, _results in engine_results}
        for (_qid, _rid), bucket in buckets.items():
            scores_by_algo: dict[str, list[float]] = bucket["scores"]

            if set(scores_by_algo) != participating:
                continue
            if len(scores_by_algo) < min_engines:
                continue

            total_weight = 0.0
            weighted_sum = 0.0
            for algo, scores in scores_by_algo.items():
                w = self._sub_weights.get(algo, 0.0)
                total_weight += w
                weighted_sum += max(scores) * w

            if total_weight == 0:
                continue

            consensus_score = weighted_sum / total_weight

            if consensus_score < cutoff:
                continue

            template = bucket["template"]
            best_individual = max(max(scores) for scores in scores_by_algo.values())

            aggregated.append(
                SearchResult(
                    query_id=template["query_id"],
                    query_precursor_mz=template["query_precursor_mz"],
                    reference_id=template["reference_id"],
                    reference_name=template["reference_name"],
                    reference_precursor_mz=template["reference_precursor_mz"],
                    score=float(consensus_score),
                    matched_peaks=template["matched_peaks"],
                    smiles=template["smiles"],
                    inchikey=template["inchikey"],
                    is_decoy=template["is_decoy"],
                    q_value=template["q_value"],
                    p_value=template["p_value"],
                    annotation_tier=template["annotation_tier"],
                    structural_similarity=float(best_individual),
                    mass_error_ppm=template["mass_error_ppm"],
                    score_breakdown={
                        algo: max(scores) for algo, scores in scores_by_algo.items()
                    },
                    reference_metadata=template.get("reference_metadata"),
                )
            )

        # ------------------------------------------------------------------
        # Phase 4: apply top_n per query (sort by consensus score desc,
        #           then by best individual score desc as tie-break)
        # ------------------------------------------------------------------
        if top_n is not None:
            by_query: dict[str, list[SearchResult]] = defaultdict(list)
            for res in aggregated:
                by_query[res["query_id"]].append(res)

            aggregated = []
            for _qid, hits in by_query.items():
                hits.sort(
                    key=lambda r: (
                        -r["score"],
                        -(r.get("structural_similarity") or 0),
                    )
                )
                aggregated.extend(hits[:top_n])

        return aggregated

    def batch_score(
        self,
        query_spectra: List[Spectrum],
        reference_spectra: List[Spectrum],
    ) -> np.ndarray:
        """Score pre-formed query--reference pairs via consensus.

        Delegates to each sub-engine and returns a weighted-consensus
        score per pair.
        """
        return super().batch_score(query_spectra, reference_spectra)

    def load_model(self, model_path: str | Path) -> None:
        """Load model weights for all sub-engines.

        Calls ``load_model`` on each sub-engine in turn.  Failures are
        logged but do not prevent other sub-engines from loading.
        """
        for algo, engine in self._sub_engines.items():
            try:
                engine.load_model(model_path)
            except Exception as exc:
                logger.warning(
                    "Failed to load model for sub-engine '%s': %s", algo, exc
                )


class CascadeEngine(_MLEngineBase):
    """Cascaded scoring engine with hierarchical filtering.

    Applies multiple similarity filters in sequence, from fast/coarse to
    slow/precise, to efficiently narrow the candidate set before running
    expensive deep learning models.

    Requires: ``pip install massflow-msms[ml]``
    """

    def _check_dependencies(self) -> None:
        """Override base check: log a warning instead of raising.

        Cascade can operate with only classical stages (cosine,
        modified_cosine) even when ML extras are partially missing.
        Individual stage availability is handled in ``_build_model``.
        """
        if not _HAS_ML:
            logger.warning(
                "ML extras are not fully available; cascade scoring "
                "will be limited to classical stages. %s",
                _ML_INSTALL_MSG,
            )

    def _build_model(self) -> None:
        """Initialize the cascade stages in order.

        Each stage in ``config.cascade_stages`` is instantiated as a
        sub-engine.  Classical engines (cosine, modified_cosine) are always
        available; ML engines require their respective dependencies.
        Stages that fail to build are skipped.
        """
        self._stages: list[
            tuple[str, SimilarityEngine | _MLEngineBase | MLEngineProtocol]
        ] = []

        for algo in self.config.cascade_stages:
            sub_cfg = _sub_engine_config(
                self.config,
                algo,
                min_score=0.0,
                min_matched_peaks=0,
            )

            try:
                engine = get_similarity_engine(sub_cfg)
                self._stages.append((algo, engine))
            except Exception:
                logger.warning(
                    "Could not initialise cascade stage '%s'.",
                    algo,
                    exc_info=True,
                )

        if not self._stages:
            logger.warning(
                "No cascade stages could be initialised. "
                "Searches will fall back to modified_cosine."
            )
        else:
            logger.info(
                "Cascade engine initialised with stages: %s",
                [a for a, _ in self._stages],
            )

        self._model_loaded = bool(self._stages)

        # HNSW state (built lazily at search time and cached per reference set).
        # The cache key is a digest of the exact float64 binned vectors and
        # record ids, not just the id sequence: swapping peak arrays under the
        # same ids must rebuild the graph (see issue #130).
        self._hnsw_index: Optional[HNSWSpectralIndex] = None
        self._hnsw_index_digest: str = ""
        self._hnsw_index_ref_ids: tuple[str, ...] = ()

        # Per-search degradation record (see ``degraded_mode_flags``).
        self._degraded_flags: list[str] = []

    @property
    def degraded_mode_flags(self) -> list[str]:
        """Degradation flags recorded by the most recent ``search()`` call.

        Values: ``cascade_stage_failed:<algo>`` per stage that raised,
        ``cascade_hnsw_failed`` when HNSW candidate retrieval failed, and
        ``cascade_fallback`` when the engine fell back to classical
        modified_cosine scoring. Degradation flags reported by stages and
        any fallback engine (for example ``cosine_undefined_pairs``) are
        propagated unchanged.
        """
        return list(self._degraded_flags)

    # ------------------------------------------------------------------
    # Classical fallback (circuit-breaker / missing-dependency safety net)
    # ------------------------------------------------------------------

    def _get_fallback_engine(self) -> SimilarityEngine:
        """Return the classical modified_cosine fallback engine.

        Used when no cascade stage can run (remote ML endpoints unreachable
        with open circuit breakers, or heavy local dependencies missing).
        The orchestrator applies empirical p-value scoring on top of these
        results at the workflow level.
        """
        if not hasattr(self, "_fallback_engine"):
            fallback_cfg = _sub_engine_config(
                self.config,
                "modified_cosine",
                min_score=0.0,
                min_matched_peaks=0,
            )
            self._fallback_engine = SimilarityEngine(fallback_cfg)
        return self._fallback_engine

    def _run_classical_fallback(
        self,
        query_spectra: List[Spectrum],
        ref_list: List[Spectrum],
        threshold: float,
        top_n: Optional[int],
        include_decoys: bool,
        ref_precursor_mzs: Optional[np.ndarray],
        ref_is_decoy: Optional[np.ndarray],
        decoy_min_relative_intensity: Optional[float],
        decoy_mz_shift_da: Optional[float],
    ) -> List[SearchResult]:
        """Run the classical fallback engine with cascade-style thresholds."""
        logger.warning(
            "Cascade unavailable; falling back to modified_cosine scoring "
            "(threshold=%.3f).",
            threshold,
        )
        self._degraded_flags.append("cascade_fallback")
        # Decoys (when requested) are already part of ``ref_list``: they were
        # appended before the cascade stages, so the fallback must not
        # generate a second decoy set.
        fallback = self._get_fallback_engine()
        results = fallback.search(
            query_spectra=query_spectra,
            reference_spectra=ref_list,
            min_score=threshold,
            top_n=top_n,
            include_decoys=False,
            ref_precursor_mzs=ref_precursor_mzs,
            ref_is_decoy=ref_is_decoy,
            decoy_min_relative_intensity=decoy_min_relative_intensity,
            decoy_mz_shift_da=decoy_mz_shift_da,
        )
        _extend_degraded_flags(self._degraded_flags, fallback)
        return results

    # ------------------------------------------------------------------
    # HNSW candidate retrieval (approximate, sub-linear)
    # ------------------------------------------------------------------

    def _get_hnsw_index(self, ref_list: List[Spectrum]) -> Optional[HNSWSpectralIndex]:
        """Return a cached HNSW index over *ref_list*, rebuilding when needed.

        The index is cached keyed by a digest of the exact ``float64``
        binned vectors, the record id order and the binning configuration.
        Reusing by id sequence alone would silently serve a graph built over
        the previous peak arrays when a caller swaps library content under
        stable ids. Returns ``None`` when hnswlib is unavailable, in which
        case callers fall back to exact scoring.

        Parameters
        ----------
        ref_list : list of Spectrum
            Reference library to index.

        Returns
        -------
        HNSWSpectralIndex or None
            The (possibly freshly built) index, or ``None`` when hnswlib is
            not installed.
        """
        from MassFlow import hnsw as hnsw_module

        if not hnsw_module._HAS_HNSWLIB:
            logger.warning(
                "hnsw_enabled is True but hnswlib is not installed; "
                "falling back to exact cascade scoring. %s",
                hnsw_module._HNSW_INSTALL_MSG,
            )
            return None

        ref_ids = tuple(str(ref.get("id")) for ref in ref_list)
        vectors = hnsw_module.bin_spectra(
            ref_list,
            bin_width=self.config.hnsw_bin_width,
            mz_min=self.config.hnsw_mz_min,
            mz_max=self.config.hnsw_mz_max,
        )
        content_digest = self._hnsw_content_digest(vectors, ref_ids)
        if self._hnsw_index is not None and self._hnsw_index_digest == content_digest:
            return self._hnsw_index

        index = hnsw_module.HNSWSpectralIndex.from_vectors(
            vectors,
            ref_ids,
            m=self.config.hnsw_m,
            ef_construction=self.config.hnsw_ef_construction,
            random_seed=self.config.hnsw_random_seed,
            max_elements=max(len(ref_list), self.config.hnsw_ef_search),
        )
        self._hnsw_index = index
        self._hnsw_index_digest = content_digest
        self._hnsw_index_ref_ids = ref_ids
        logger.info(
            "Built HNSW index over %d reference spectra "
            "(dim=%d, M=%d, ef_construction=%d, digest=%s).",
            len(ref_list),
            index.dim,
            index.m,
            index.ef_construction,
            content_digest[:16],
        )
        return index

    def _hnsw_content_digest(
        self,
        vectors: np.ndarray,
        ref_ids: Sequence[str],
    ) -> str:
        """Digest the exact indexed content plus binning configuration.

        Parameters
        ----------
        vectors : np.ndarray
            ``float64`` binned reference matrix from
            :func:`MassFlow.hnsw.bin_spectra`.
        ref_ids : sequence of str
            Record id order used as hnswlib labels.

        Returns
        -------
        str
            Lowercase SHA-256 hex digest. Deterministic across platforms
            because the vector bytes are written little-endian ``float64``.
        """
        digest = hashlib.sha256()
        digest.update(
            (
                f"{self.config.hnsw_bin_width:.17g}|"
                f"{self.config.hnsw_mz_min:.17g}|"
                f"{self.config.hnsw_mz_max:.17g}|"
                f"{self.config.hnsw_m}|"
                f"{self.config.hnsw_ef_construction}|"
                f"{self.config.hnsw_random_seed}|"
                f"{len(ref_ids)}|"
            ).encode("utf-8")
        )
        for ref_id in ref_ids:
            encoded = ref_id.encode("utf-8")
            digest.update(len(encoded).to_bytes(8, "big"))
            digest.update(encoded)
        digest.update(np.ascontiguousarray(vectors, dtype="<f8").tobytes())
        return digest.hexdigest()

    def _hnsw_candidate_ids(
        self,
        index: HNSWSpectralIndex,
        query_spectra: List[Spectrum],
        n_refs: int,
    ) -> set[str]:
        """Retrieve candidate reference ids for *query_spectra* from *index*.

        Retrieves ``hnsw_candidates_per_query`` neighbours per query spectrum
        using ``hnsw_ef_search``, then unions the per-query candidate lists.
        These candidates are approximate (the underlying similarity is
        non-metric), so exact scoring must follow.

        Parameters
        ----------
        index : HNSWSpectralIndex
            Populated index over the reference library.
        query_spectra : list of Spectrum
            Query spectra to vectorize and search.
        n_refs : int
            Total reference count (caps ``k``).

        Returns
        -------
        set[str]
            Union of reference ids retrieved for any query.
        """
        from MassFlow import hnsw as hnsw_module

        k = min(self.config.hnsw_candidates_per_query, n_refs)
        query_vectors = hnsw_module.bin_spectra(
            query_spectra,
            bin_width=self.config.hnsw_bin_width,
            mz_min=self.config.hnsw_mz_min,
            mz_max=self.config.hnsw_mz_max,
        )
        candidate_id_lists, _ = index.query(
            query_vectors,
            k=k,
            ef_search=self.config.hnsw_ef_search,
        )
        return {
            spectrum_id for per_query in candidate_id_lists for spectrum_id in per_query
        }

    def search(
        self,
        query_spectra: List[Spectrum],
        reference_spectra: Iterable[Spectrum],
        min_score: float | None = None,
        top_n: int | None = None,
        include_decoys: bool = True,
        ref_precursor_mzs: np.ndarray | None = None,
        ref_is_decoy: np.ndarray | None = None,
        decoy_min_relative_intensity: float | None = None,
        decoy_mz_shift_da: float | None = None,
    ) -> List[SearchResult]:
        """Run cascaded similarity search with sequential filtering.

        Each stage in the cascade scores the query-reference pairs with an
        increasingly strict threshold.  After each stage, only reference
        spectra that produced at least one hit above the stage threshold
        are passed to the next stage.  This narrows the candidate set
        progressively, reserving expensive models for the most promising
        candidates.  Survival is judged per ``(query, reference)`` pair: a
        final result must have been evaluated and passed by every earlier
        stage for that same pair (exact-scoring path; HNSW retrieval and the
        stage-failure fallback are not per-pair).

        When ``hnsw_enabled`` is True, an optional Phase 0 retrieves a small
        candidate set per query from a HNSW (Hierarchical Navigable Small
        World) graph built over binned reference spectra, giving sub-linear
        candidate generation for massive libraries. Because spectral
        similarity is non-metric, HNSW only *generates* candidates; the
        exact stages below always follow, and any HNSW failure falls back
        to exact scoring over the full reference set.

        **Threshold semantics**

        * ``cascade_lower_bound`` is used as the ``min_score`` for every
          stage *except the last*.
        * ``cascade_upper_bound`` (or the explicit ``min_score`` override)
          is used as ``min_score`` for the **last** stage only.

        Parameters
        ----------
        query_spectra : List[matchms.Spectrum]
            Experimental spectra to annotate.
        reference_spectra : Iterable[matchms.Spectrum]
            Reference library spectra.
        min_score : float or None
            Override for the final-stage (cascade_upper_bound) threshold.
        top_n : int or None
            Maximum hits per query in the final output.
        include_decoys : bool
            Whether sub-engines should generate and score decoys.
        ref_precursor_mzs : np.ndarray or None
            Pre-computed reference precursor m/z array (passed through).
        ref_is_decoy : np.ndarray or None
            Pre-computed reference decoy flags (passed through).
        decoy_min_relative_intensity : float or None, optional
            Decoy noise floor used when this call generates decoys.
        decoy_mz_shift_da : float or None, optional
            Decoy m/z jitter used when this call generates decoys.

        Returns
        -------
        List[SearchResult]
            Final-stage results after cascaded filtering.
        """
        # Reset before the empty-input short-circuit so failed searches never
        # leak their degradation state into a later call.
        self._degraded_flags = []
        if not query_spectra or not reference_spectra:
            return []

        ref_list = list(reference_spectra)
        _require_reference_record_ids(ref_list, include_decoys=include_decoys)
        lower_bound = self.config.cascade_lower_bound
        upper_bound = (
            min_score if min_score is not None else self.config.cascade_upper_bound
        )

        # Decoys participate in the cascade exactly like targets: they are
        # generated ONCE here and then winnowed by the same stages. The
        # stages below always search with include_decoys=False so decoys are
        # never duplicated. (Without this, decoys would never be scored in
        # the single-file/streaming execution path and the FDR null would be
        # empty.)
        if include_decoys:
            generated_decoys = generate_decoys(
                ref_list,
                min_relative_intensity=(
                    decoy_min_relative_intensity
                    if decoy_min_relative_intensity is not None
                    else _DEFAULT_DECOY_MIN_RELATIVE_INTENSITY
                ),
                mz_shift_da=(
                    decoy_mz_shift_da
                    if decoy_mz_shift_da is not None
                    else _DEFAULT_DECOY_MZ_SHIFT_DA
                ),
            )
            ref_list = ref_list + generated_decoys
            if ref_precursor_mzs is not None:
                decoy_precursor_mzs = np.array(
                    [
                        float(decoy.get("precursor_mz"))
                        if decoy.get("precursor_mz") is not None
                        else 0.0
                        for decoy in generated_decoys
                    ],
                    dtype=np.float64,
                )
                ref_precursor_mzs = np.concatenate(
                    [ref_precursor_mzs, decoy_precursor_mzs]
                )
            if ref_is_decoy is not None:
                ref_is_decoy = np.concatenate(
                    [ref_is_decoy, np.ones(len(generated_decoys), dtype=bool)]
                )

        if not self._stages:
            return self._run_classical_fallback(
                query_spectra,
                ref_list,
                upper_bound,
                top_n,
                include_decoys,
                ref_precursor_mzs,
                ref_is_decoy,
                decoy_min_relative_intensity,
                decoy_mz_shift_da,
            )

        # ------------------------------------------------------------------
        # Phase 0 (optional): HNSW approximate candidate retrieval.
        #
        # The HNSW graph is built over binned reference spectra and used to
        # fetch a small candidate set per query in sub-linear time. Because
        # spectral similarity is non-metric this stage only *generates*
        # candidates — the exact cascade stages below always follow. On
        # failure (e.g. hnswlib missing) the cascade falls back to exact
        # scoring over the full reference set.
        # ------------------------------------------------------------------
        current_refs: list[Spectrum] = ref_list
        current_ref_precursor_mzs = ref_precursor_mzs
        current_ref_is_decoy = ref_is_decoy

        if self.config.hnsw_enabled:
            try:
                hnsw_index = self._get_hnsw_index(ref_list)
                if hnsw_index is not None:
                    candidate_ids = self._hnsw_candidate_ids(
                        hnsw_index, query_spectra, len(ref_list)
                    )
                    hnsw_filtered_refs: list[Spectrum] = []
                    hnsw_filtered_indices: list[int] = []
                    for ref_index, ref in enumerate(current_refs):
                        if str(ref.get("id")) in candidate_ids:
                            hnsw_filtered_refs.append(ref)
                            hnsw_filtered_indices.append(ref_index)

                    logger.debug(
                        "HNSW candidate retrieval kept %d/%d references "
                        "for exact cascade scoring.",
                        len(hnsw_filtered_refs),
                        len(current_refs),
                    )
                    if not hnsw_filtered_refs:
                        self._degraded_flags.append("cascade_hnsw_no_candidates")
                        return []

                    current_refs = hnsw_filtered_refs
                    if current_ref_precursor_mzs is not None:
                        current_ref_precursor_mzs = current_ref_precursor_mzs[
                            hnsw_filtered_indices
                        ]
                    if current_ref_is_decoy is not None:
                        current_ref_is_decoy = current_ref_is_decoy[
                            hnsw_filtered_indices
                        ]
            except Exception as exc:
                logger.warning(
                    "HNSW candidate retrieval failed (%s); falling back "
                    "to full cascade scoring.",
                    exc,
                )
                self._degraded_flags.append("cascade_hnsw_failed")

        # ------------------------------------------------------------------
        # Phase 1: run stages sequentially, winnowing the reference set
        # ------------------------------------------------------------------

        # Pair-level eligibility: a final result must have been evaluated, and
        # passed, by every earlier stage for the same (query, reference) pair.
        # Reference-level narrowing below only avoids rescoring references that
        # no query kept; it does not make a pair eligible for another query.
        surviving_pairs_per_stage: list[set[tuple[str, str]]] = []
        for stage_idx, (algo, engine) in enumerate(self._stages):
            is_last = stage_idx == len(self._stages) - 1
            stage_threshold = upper_bound if is_last else lower_bound

            try:
                stage_results = engine.search(
                    query_spectra=query_spectra,
                    reference_spectra=current_refs,
                    min_score=stage_threshold,
                    top_n=None,  # collect all for candidate filtering
                    include_decoys=False,  # decoys handled once at the end
                    ref_precursor_mzs=current_ref_precursor_mzs,
                    ref_is_decoy=current_ref_is_decoy,
                )
            except Exception as exc:
                logger.warning(
                    "Cascade stage %d ('%s') failed, stopping cascade: %s",
                    stage_idx + 1,
                    algo,
                    exc,
                )
                _extend_degraded_flags(self._degraded_flags, engine)
                self._degraded_flags.append(f"cascade_stage_failed:{algo}")
                # A failed stage means the cascade cannot continue filtering.
                # Fall back to classical modified_cosine scoring over the
                # current candidate set so the run still produces annotations
                # (e.g. remote ML endpoint unreachable with an open circuit
                # breaker), instead of silently returning no results.
                return self._run_classical_fallback(
                    query_spectra,
                    current_refs,
                    stage_threshold,
                    top_n,
                    include_decoys,
                    current_ref_precursor_mzs,
                    current_ref_is_decoy,
                    decoy_min_relative_intensity,
                    decoy_mz_shift_da,
                )

            _extend_degraded_flags(self._degraded_flags, engine)
            if is_last:
                # Final stage: these are the results to return (after
                # applying top_n), restricted to pairs every earlier stage
                # evaluated and passed.
                final_results = [
                    res
                    for res in stage_results
                    if all(
                        (res["query_id"], res["reference_id"]) in surviving_pairs
                        for surviving_pairs in surviving_pairs_per_stage
                    )
                ]
            else:
                # Intermediate stage: record surviving pairs, then collect
                # reference IDs that survived and use them to filter the
                # reference set for the next stage.
                surviving_pairs_per_stage.append(
                    {(res["query_id"], res["reference_id"]) for res in stage_results}
                )
                surviving_ref_ids: set[str] = set()
                for res in stage_results:
                    surviving_ref_ids.add(res["reference_id"])

                if not surviving_ref_ids:
                    # No candidates passed this stage; stop early.
                    logger.debug(
                        "Cascade stage %d ('%s'): no candidates survived; "
                        "stopping cascade.",
                        stage_idx + 1,
                        algo,
                    )
                    return []

                logger.debug(
                    "Cascade stage %d ('%s'): %d candidates survived (of %d).",
                    stage_idx + 1,
                    algo,
                    len(surviving_ref_ids),
                    len(current_refs),
                )

                # Filter reference list and aligned arrays
                filtered_refs: list[Spectrum] = []
                filtered_indices: list[int] = []
                for i, ref in enumerate(current_refs):
                    ref_id = str(ref.get("id"))
                    if ref_id in surviving_ref_ids:
                        filtered_refs.append(ref)
                        filtered_indices.append(i)

                current_refs = filtered_refs

                # Align pre-computed arrays if they were provided
                if current_ref_precursor_mzs is not None:
                    current_ref_precursor_mzs = current_ref_precursor_mzs[
                        filtered_indices
                    ]
                if current_ref_is_decoy is not None:
                    current_ref_is_decoy = current_ref_is_decoy[filtered_indices]

        # ------------------------------------------------------------------
        # Phase 2: apply top_n to final results
        # ------------------------------------------------------------------
        if top_n is not None:
            by_query: dict[str, list[SearchResult]] = defaultdict(list)
            for res in final_results:
                by_query[res["query_id"]].append(res)

            final_results = []
            for _qid, hits in by_query.items():
                hits.sort(key=lambda r: -r["score"])
                final_results.extend(hits[:top_n])

        return final_results

    def batch_score(
        self,
        query_spectra: List[Spectrum],
        reference_spectra: List[Spectrum],
    ) -> np.ndarray:
        """Score pre-formed query--reference pairs via cascade.

        Uses the last cascade stage for batch scoring.
        """
        self._degraded_flags = []
        if not self._stages:
            return np.full(len(query_spectra), np.nan, dtype=np.float64)
        _, last_engine = self._stages[-1]
        scores = last_engine.batch_score(query_spectra, reference_spectra)
        _extend_degraded_flags(self._degraded_flags, last_engine)
        return scores

    def load_model(self, model_path: str | Path) -> None:
        """Load model weights for all cascade stages.

        Calls ``load_model`` on each stage engine in turn.  Failures are
        logged but do not prevent other stages from loading.
        """
        for algo, engine in self._stages:
            try:
                engine.load_model(model_path)
            except Exception as exc:
                logger.warning(
                    "Failed to load model for cascade stage '%s': %s", algo, exc
                )


class MLRouter:
    """Dynamically route query spectra between classical and ML scoring engines.

    The router evaluates each query spectrum's :class:`TriageProfile` against
    user-defined thresholds in ``SimilarityConfig`` and dispatches to either a
    fast classical engine ("easy" spectra) or a more sophisticated ML engine
    ("hard" spectra such as chimeric, low-S/N, or unassigned neutral losses).

    If the ML engine fails or exceeds ``routing_ml_timeout_seconds``, the
    router automatically falls back to ``routing_fallback_engine`` and logs a
    warning without aborting the batch.

    **Multiprocessing compatibility**

    The router is instantiated inside the worker process.  Only the (small,
    pickle-safe) ``SimilarityConfig`` travels across the process boundary.
    Engine instances are built lazily on first use within each worker.

    Parameters
    ----------
    config : SimilarityConfig
        Pipeline configuration containing routing thresholds and engine choices.
    """

    def __init__(self, config: SimilarityConfig) -> None:
        self._config = config
        self._easy_engine: (
            SimilarityEngine | _MLEngineBase | MLEngineProtocol | None
        ) = None
        self._hard_engine: (
            SimilarityEngine | _MLEngineBase | MLEngineProtocol | None
        ) = None
        self._fallback_engine: SimilarityEngine | None = None
        # Per-search degradation record (see ``degraded_mode_flags``).
        self._degraded_flags: list[str] = []

    @property
    def degraded_mode_flags(self) -> list[str]:
        """Degradation flags recorded by the most recent ``route_and_search``.

        Value: ``routing_hard_fallback:<engine>`` when the hard (ML) engine
        failed or timed out and the batch was re-run with the configured
        classical fallback engine. Degradation flags reported by the easy,
        hard, and fallback engines are propagated unchanged.
        """
        return list(self._degraded_flags)

    # ------------------------------------------------------------------
    # Lazy engine builders
    # ------------------------------------------------------------------

    def _get_easy_engine(self) -> SimilarityEngine | _MLEngineBase | MLEngineProtocol:
        if self._easy_engine is None:
            easy_cfg = _sub_engine_config(
                self._config,
                self._config.routing_easy_engine,
            )
            self._easy_engine = get_similarity_engine(easy_cfg)
        return self._easy_engine

    def _get_hard_engine(self) -> SimilarityEngine | _MLEngineBase | MLEngineProtocol:
        if self._hard_engine is None:
            hard_algo = self._config.routing_hard_engine
            if hard_algo not in _ML_ENGINE_REGISTRY:
                logger.warning(
                    "routing_hard_engine '%s' is not an ML engine; "
                    "using modified_cosine as hard engine instead.",
                    hard_algo,
                )
                hard_algo = "modified_cosine"  # type: ignore[assignment]

            hard_cfg = _sub_engine_config(
                self._config,
                hard_algo,
                min_score=0.0,  # collect all hits; FDR applied later
                min_matched_peaks=0,
                # Forward consensus/cascade settings if applicable
                consensus_weights=self._config.consensus_weights,
                consensus_min_engines=self._config.consensus_min_engines,
                cascade_lower_bound=self._config.cascade_lower_bound,
                cascade_upper_bound=self._config.cascade_upper_bound,
                cascade_stages=self._config.cascade_stages,
            )
            self._hard_engine = get_similarity_engine(hard_cfg)
        return self._hard_engine

    def _get_fallback_engine(self) -> SimilarityEngine:
        if self._fallback_engine is None:
            fb_cfg = _sub_engine_config(
                self._config,
                self._config.routing_fallback_engine,
            )
            eng = get_similarity_engine(fb_cfg)
            if not isinstance(eng, SimilarityEngine):
                raise RuntimeError(
                    f"routing_fallback_engine '{self._config.routing_fallback_engine}' "
                    "must be a classical engine (cosine or modified_cosine)."
                )
            self._fallback_engine = eng
        return self._fallback_engine

    # ------------------------------------------------------------------
    # Classification
    # ------------------------------------------------------------------

    def classify(self, spectrum: Spectrum) -> Literal["easy", "hard"]:
        """Classify a single query spectrum as 'easy' or 'hard'.

        The decision is based on the spectrum's ``TriageProfile`` evaluated
        against the router's configured thresholds.

        Parameters
        ----------
        spectrum : matchms.Spectrum
            Query spectrum with optional ``triage_flags`` metadata.

        Returns
        -------
        Literal['easy', 'hard']
            Routing decision for this spectrum.
        """
        profile = TriageProfile.from_spectrum_metadata(spectrum.metadata)

        # Check individual thresholds ---------------------------------------------------
        reasons: list[str] = []

        # Chimeric spectra
        if profile.is_chimeric:
            action = self._config.routing_chimeric_action
            if action == "hard":
                reasons.append("chimeric")

        # Low precursor purity
        if (
            profile.precursor_purity is not None
            and profile.precursor_purity
            < self._config.routing_precursor_purity_threshold
        ):
            reasons.append("low_precursor_purity")

        # Missing MS1 purity
        if profile.missing_ms1_purity:
            reasons.append("missing_ms1_purity")

        # Low abundance precursor
        if profile.low_abundance_precursor:
            reasons.append("low_abundance_precursor")

        # Low S/N
        if (
            profile.signal_to_noise is not None
            and profile.signal_to_noise < self._config.routing_snr_threshold
        ):
            reasons.append("low_snr")
        elif profile.low_signal_to_noise:
            reasons.append("low_snr")

        # Unassigned neutral losses
        if profile.unassigned_neutral_losses:
            reasons.append("unassigned_neutral_losses")

        # Aggregate difficulty check
        if len(reasons) >= self._config.routing_min_difficulty_flags:
            logger.debug(
                "Spectrum %s routed to HARD engine — reasons: %s",
                spectrum.get("id", "<unknown>"),
                ", ".join(reasons),
            )
            return "hard"

        return "easy"

    # ------------------------------------------------------------------
    # Main search dispatch
    # ------------------------------------------------------------------

    def route_and_search(
        self,
        query_spectra: List[Spectrum],
        reference_spectra: Iterable[Spectrum],
        include_decoys: bool = True,
        ref_precursor_mzs: np.ndarray | None = None,
        ref_is_decoy: np.ndarray | None = None,
        decoy_min_relative_intensity: float | None = None,
        decoy_mz_shift_da: float | None = None,
    ) -> List[SearchResult]:
        """Classify queries and dispatch to the appropriate engine.

        Queries classified as "easy" go to ``routing_easy_engine``;
        queries classified as "hard" go to ``routing_hard_engine``.

        If the hard engine raises an exception or times out (see
        ``routing_ml_timeout_seconds``), the hard batch is re-run through
        ``routing_fallback_engine`` and a warning is logged.

        Parameters
        ----------
        query_spectra : list of matchms.Spectrum
            Experimental query spectra.
        reference_spectra : iterable of matchms.Spectrum
            Reference library spectra.
        include_decoys : bool
            Whether engines should generate and score decoy spectra.
        ref_precursor_mzs : np.ndarray or None
            Pre-computed reference precursor m/z array.
        ref_is_decoy : np.ndarray or None
            Pre-computed reference decoy flags.
        decoy_min_relative_intensity : float or None, optional
            Decoy noise floor passed through to engines that generate decoys.
        decoy_mz_shift_da : float or None, optional
            Decoy m/z jitter passed through to engines that generate decoys.

        Returns
        -------
        list of SearchResult
            Combined results from all engines, tagged with ``routed_via``
            in the ``score_breakdown`` dict (or a new top-level entry
            ``routed_via``).
        """
        # --- Classify every query ------------------------------------------------
        easy_queries: List[Spectrum] = []
        hard_queries: List[Spectrum] = []

        # Reset the per-search degradation record.
        self._degraded_flags = []

        for q in query_spectra:
            decision = self.classify(q)
            if decision == "hard":
                hard_queries.append(q)
            else:
                easy_queries.append(q)

        n_total = len(query_spectra)
        n_easy = len(easy_queries)
        n_hard = len(hard_queries)
        logger.info(
            "MLRouter: %d/%d queries classified as EASY, %d/%d as HARD.",
            n_easy,
            n_total,
            n_hard,
            n_total,
        )

        all_results: List[SearchResult] = []

        # --- Easy batch ----------------------------------------------------------
        if easy_queries:
            easy_engine = self._get_easy_engine()
            easy_results = easy_engine.search(
                query_spectra=easy_queries,
                reference_spectra=reference_spectra,
                include_decoys=include_decoys,
                ref_precursor_mzs=ref_precursor_mzs,
                ref_is_decoy=ref_is_decoy,
                decoy_min_relative_intensity=decoy_min_relative_intensity,
                decoy_mz_shift_da=decoy_mz_shift_da,
            )
            _extend_degraded_flags(self._degraded_flags, easy_engine)
            # Tag results with routing information
            for res in easy_results:
                breakdown: dict[str, float | str] = dict(
                    res.get("score_breakdown") or {}
                )
                breakdown["routed_via"] = self._config.routing_easy_engine
                res["score_breakdown"] = breakdown  # type: ignore[arg-type,typeddict-item]
                res["routed_via"] = self._config.routing_easy_engine  # type: ignore[typeddict-unknown-key]
            all_results.extend(easy_results)
            logger.debug("Easy engine returned %d results.", len(easy_results))

        # --- Hard batch (with timeout + fallback) --------------------------------
        if hard_queries:
            hard_results = self._run_hard_with_fallback(
                hard_queries,
                reference_spectra,
                include_decoys=include_decoys,
                ref_precursor_mzs=ref_precursor_mzs,
                ref_is_decoy=ref_is_decoy,
                decoy_min_relative_intensity=decoy_min_relative_intensity,
                decoy_mz_shift_da=decoy_mz_shift_da,
            )
            # Tag results with routing information
            routed_tag: str = self._config.routing_hard_engine
            for res in hard_results:
                breakdown = dict(res.get("score_breakdown") or {})
                # Determine the actual engine that produced this result
                used_engine: str = (
                    self._config.routing_fallback_engine
                    if res.get("_fallback")
                    else routed_tag
                )
                breakdown["routed_via"] = used_engine
                res["score_breakdown"] = breakdown  # type: ignore[arg-type,typeddict-item]
                res["routed_via"] = used_engine  # type: ignore[typeddict-unknown-key]
            all_results.extend(hard_results)

        return all_results

    def _run_hard_with_fallback(
        self,
        hard_queries: List[Spectrum],
        reference_spectra: Iterable[Spectrum],
        include_decoys: bool,
        ref_precursor_mzs: np.ndarray | None,
        ref_is_decoy: np.ndarray | None,
        decoy_min_relative_intensity: float | None = None,
        decoy_mz_shift_da: float | None = None,
    ) -> List[SearchResult]:
        """Run the hard engine with a timeout; fall back on failure.

        Uses ``concurrent.futures.ThreadPoolExecutor`` to enforce the
        ``routing_ml_timeout_seconds`` deadline.  If the hard engine
        raises or times out, the fallback engine processes the batch.
        """
        timeout = self._config.routing_ml_timeout_seconds
        ref_list = list(reference_spectra)  # materialise for reuse

        hard_engine = self._get_hard_engine()

        def _hard_search() -> List[SearchResult]:
            return hard_engine.search(
                query_spectra=hard_queries,
                reference_spectra=ref_list,
                include_decoys=include_decoys,
                ref_precursor_mzs=ref_precursor_mzs,
                ref_is_decoy=ref_is_decoy,
                decoy_min_relative_intensity=decoy_min_relative_intensity,
                decoy_mz_shift_da=decoy_mz_shift_da,
            )

        try:
            with concurrent.futures.ThreadPoolExecutor(max_workers=1) as executor:
                future = executor.submit(_hard_search)
                results = future.result(timeout=timeout)
            _extend_degraded_flags(self._degraded_flags, hard_engine)
            logger.info(
                "Hard engine completed successfully (%d results).", len(results)
            )
            return results
        except concurrent.futures.TimeoutError:
            logger.warning(
                "Hard engine '%s' timed out after %.1f s for %d queries; "
                "falling back to '%s'.",
                self._config.routing_hard_engine,
                timeout,
                len(hard_queries),
                self._config.routing_fallback_engine,
            )
            self._degraded_flags.append(
                f"routing_hard_fallback:{self._config.routing_fallback_engine}"
            )
        except Exception as exc:
            logger.warning(
                "Hard engine '%s' failed: %s; falling back to '%s'.",
                self._config.routing_hard_engine,
                exc,
                self._config.routing_fallback_engine,
            )
            self._degraded_flags.append(
                f"routing_hard_fallback:{self._config.routing_fallback_engine}"
            )

        # --- Fallback path -------------------------------------------------------
        fallback = self._get_fallback_engine()
        fb_results = fallback.search(
            query_spectra=hard_queries,
            reference_spectra=ref_list,
            include_decoys=include_decoys,
            ref_precursor_mzs=ref_precursor_mzs,
            ref_is_decoy=ref_is_decoy,
            decoy_min_relative_intensity=decoy_min_relative_intensity,
            decoy_mz_shift_da=decoy_mz_shift_da,
        )
        _extend_degraded_flags(self._degraded_flags, fallback)
        for res in fb_results:
            res["_fallback"] = True  # type: ignore[typeddict-unknown-key]
        logger.info(
            "Fallback engine '%s' returned %d results for hard queries.",
            self._config.routing_fallback_engine,
            len(fb_results),
        )
        return fb_results


# ---------------------------------------------------------------------------
# ML engine registry (populated from entry points)
# ---------------------------------------------------------------------------
# External packages (e.g. ``massflow-ml``) register their engine classes via
# the ``massflow.similarity_engines`` entry-point group.  The registry is
# populated once at module import time and cached for the lifetime of the
# process.  Built-in engines defined in this module are also registered
# through the same mechanism (see pyproject.toml).

_ML_ENGINE_REGISTRY: dict[str, type] = {}


def _discover_ml_engines() -> dict[str, type]:
    """Discover ML engine classes from registered entry points.

    Scans the ``massflow.similarity_engines`` entry-point group and returns
    a mapping of algorithm name → engine class.  Entry points that fail to
    load are logged and skipped.

    Returns
    -------
    dict[str, type]
        Algorithm name → engine class.
    """
    registry: dict[str, type] = {}
    try:
        eps = importlib.metadata.entry_points(group="massflow.similarity_engines")
    except TypeError:
        # Python < 3.12: entry_points() takes no arguments.
        # Filter the full dict manually.
        all_eps = importlib.metadata.entry_points()
        eps = all_eps.select(group="massflow.similarity_engines")  # type: ignore[union-attr]

    for ep in eps:
        try:
            engine_cls = ep.load()
        except Exception as exc:
            logger.debug(
                "Failed to load similarity engine entry point '%s': %s",
                ep.name,
                exc,
            )
            continue
        if not isinstance(engine_cls, type):
            logger.warning(
                "Entry point '%s' did not resolve to a class (got %s); skipping.",
                ep.name,
                type(engine_cls).__name__,
            )
            continue
        if not issubclass(engine_cls, MLEngineProtocol):
            logger.warning(
                "Entry point '%s' (%s) does not implement MLEngineProtocol; skipping.",
                ep.name,
                engine_cls.__name__,
            )
            continue
        registry[ep.name] = engine_cls
        logger.debug("Registered ML engine '%s' → %s", ep.name, engine_cls.__name__)

    return registry


# Populate the registry at import time.
_ML_ENGINE_REGISTRY = _discover_ml_engines()


# ---------------------------------------------------------------------------
# Legacy alias (deprecated; use ``get_similarity_engine`` or
# ``_ML_ENGINE_REGISTRY`` directly).
# ---------------------------------------------------------------------------
_ML_ENGINE_MAP = _ML_ENGINE_REGISTRY


def get_similarity_engine(
    config: SimilarityConfig,
) -> SimilarityEngine | _MLEngineBase | MLEngineProtocol:
    """Factory function to instantiate the appropriate similarity engine.

    Returns a ``SimilarityEngine`` for classical algorithms (cosine,
    modified_cosine) or an ``_MLEngineBase`` subclass for ML-based algorithms
    (spec2vec, ms2deepscore, consensus, cascade).

    ML engines are discovered dynamically from the
    ``massflow.similarity_engines`` entry-point group, enabling external
    packages (such as ``massflow-ml``) to register their own scoring engines
    without modifying core MassFlow source code.

    Parameters
    ----------
    config : SimilarityConfig
        The configuration object detailing the algorithm choice.

    Returns
    -------
    SimilarityEngine or _MLEngineBase
        The instantiated engine ready to perform ``.search()``.

    Raises
    ------
    ValueError
        If the requested algorithm is not recognised by any registered engine.
    RuntimeError
        If an ML algorithm is requested but its required dependencies
        (PyTorch, Gensim, etc.) are not installed.
    """
    algo = config.algorithm

    # Classical algorithms: always available with zero overhead.
    if algo in ("cosine", "modified_cosine", "spectral_entropy"):
        return SimilarityEngine(config)

    # ── Remote ML endpoints (massflow-ml satellite boundary) ────────────
    # When an endpoint is configured for the requested algorithm, scoring is
    # delegated to the remote service through a circuit-breaker-protected
    # client instead of requiring a local installation of the heavy
    # dependencies (PyTorch, Gensim, spec2vec, ms2deepscore).
    remote_endpoint = (config.ml_endpoints or {}).get(algo)
    if remote_endpoint:
        from MassFlow.ml_client import RemoteMLEngine

        logger.info(
            "Routing algorithm '%s' to remote ML endpoint '%s'.",
            algo,
            remote_endpoint,
        )
        return RemoteMLEngine(
            algorithm=algo,
            endpoint=remote_endpoint,
            timeout_seconds=config.ml_request_timeout_seconds,
            circuit_failure_threshold=config.ml_circuit_breaker_threshold,
            circuit_cooldown_seconds=config.ml_circuit_breaker_cooldown_seconds,
        )

    # ML / meta algorithms: resolve via the entry-point registry.
    if algo in _ML_ENGINE_REGISTRY:
        engine_cls = _ML_ENGINE_REGISTRY[algo]
        try:
            return engine_cls(config)
        except RuntimeError:
            # Re-raise RuntimeError (e.g. from _check_dependencies) with a
            # clearer user-facing message.
            raise RuntimeError(
                f"Algorithm '{algo}' requires the machine-learning extras. "
                + _ML_INSTALL_MSG
            )

    raise ValueError(
        f"Unsupported algorithm: '{algo}'. "
        f"Available classical algorithms: cosine, modified_cosine, "
        f"spectral_entropy. "
        f"Registered ML algorithms: {list(_ML_ENGINE_REGISTRY.keys()) or 'none'}."
    )
