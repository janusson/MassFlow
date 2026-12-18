"""Measure HNSW candidate and final-hit recall against exhaustive scoring (#130).

This is a diagnostic, not a recall guarantee. HNSW retrieves a bounded
candidate set from binned vectors; exact scoring then applies only to those
retrieved pairs. Any pair omitted by the approximate stage cannot be recovered
by exact rescoring.

Two cohorts are supported:

* ``synthetic`` — deterministic mixed-frame/adduct/duplicate-identity edge
  cases (development only).
* ``development`` — the 20 prespecified development queries of the frozen
  MassBank ``massbank-ae-diagnostic-v1`` cohort, rebuilt from the pinned
  archive. Parameter sweeps are permitted here.
* ``measured`` — the frozen measured test cohort (``query.mgf`` /
  ``library.msp``) evaluated only at fixed production defaults. No sweep is
  accepted on this cohort.

Outputs record, for every query and parameter combination, exact hit pairs,
retrieved hit pairs and the per-query missed eligible pairs with their exact
scores.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Sequence

import numpy as np
from matchms import Spectrum

from MassFlow import hnsw as hnsw_module
from MassFlow.config import SimilarityConfig
from MassFlow.io import load_spectra
from MassFlow.similarity import CascadeEngine, SimilarityEngine
from scripts.validation_benchmark import dataset

DEFAULT_CACHE = Path.home() / ".cache" / "massflow-validation"
DEFAULT_SWEEP_BIN_WIDTHS = (0.5, 1.0, 2.0)
DEFAULT_SWEEP_K = (50, 200)
DEFAULT_SWEEP_EF_SEARCH = (100, 200, 400)
DEFAULT_SWEEP_THRESHOLDS = (0.6, 0.7, 0.8)
DEFAULT_MIN_MATCHED_PEAKS = 3
DEFAULT_METHODS = ("cosine", "modified_cosine")


def sha256_file(path: Path) -> str:
    """Return the lowercase SHA-256 digest of *path*.

    Parameters
    ----------
    path : Path
        File to hash.

    Returns
    -------
    str
        Hexadecimal digest.
    """
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def _spectrum_signature(spectrum: Spectrum) -> str:
    """Return a stable content hash for a loader spectrum's peaks/metadata."""
    digest = hashlib.sha256()
    digest.update(str(spectrum.get("id", "")).encode("utf-8"))
    digest.update(str(spectrum.get("precursor_mz", "")).encode("utf-8"))
    digest.update(np.ascontiguousarray(spectrum.peaks.mz, dtype="<f8").tobytes())
    digest.update(
        np.ascontiguousarray(spectrum.peaks.intensities, dtype="<f8").tobytes()
    )
    return digest.hexdigest()


def corpus_digest(spectra: Sequence[Spectrum]) -> str:
    """Digest a spectrum sequence by id order and float64 peak content."""
    digest = hashlib.sha256()
    for spectrum in spectra:
        digest.update(_spectrum_signature(spectrum).encode("ascii"))
    return digest.hexdigest()


def _make_spectrum(
    identifier: str,
    mz: Sequence[float] | np.ndarray,
    intensities: Sequence[float] | np.ndarray,
    precursor_mz: float,
    *,
    adduct: str = "[M+H]+",
    ionmode: str = "positive",
    inchikey: str | None = None,
) -> Spectrum:
    """Build a deterministic synthetic spectrum with mixed-frame metadata."""
    metadata: dict[str, Any] = {
        "id": identifier,
        "compound_name": identifier,
        "precursor_mz": float(precursor_mz),
        "adduct": adduct,
        "charge": 1 if ionmode == "positive" else -1,
        "ionmode": ionmode,
        "instrument": "synthetic",
        "collision_energy": "20 eV",
    }
    if inchikey is not None:
        metadata["inchikey"] = inchikey
    return Spectrum(
        np.asarray(sorted(mz), dtype=np.float64),
        np.asarray(intensities, dtype=np.float64),
        metadata=metadata,
        metadata_harmonization=False,
    )


def build_synthetic_cohort() -> tuple[list[Spectrum], list[Spectrum], dict[str, Any]]:
    """Create mixed-frame/adduct/duplicate-identity edge spectra.

    Returns
    -------
    tuple[list[Spectrum], list[Spectrum], dict[str, Any]]
        Queries, references and a description of the edge cases covered.
    """
    rng = np.random.default_rng(130)
    references: list[Spectrum] = []
    for index in range(24):
        n_peaks = max(4, int(rng.poisson(12)))
        mz = np.sort(rng.uniform(60.0, 700.0, size=n_peaks))
        intensities = rng.uniform(0.02, 1.0, size=n_peaks)
        frame = index % 3
        adduct = ("[M+H]+", "[M+Na]+", "[M-H]-")[frame]
        ionmode = "negative" if frame == 2 else "positive"
        references.append(
            _make_spectrum(
                f"synth_ref_{index:03d}",
                mz,
                intensities,
                float(rng.uniform(150.0, 800.0)),
                adduct=adduct,
                ionmode=ionmode,
                inchikey=(f"AAAAAAAAAAAA{index % 5:02d}-BBBBBBBBBB-N"),
            )
        )

    base = references[0]
    jittered_mz = base.peaks.mz + rng.uniform(-0.002, 0.002, base.peaks.mz.size)
    queries: list[Spectrum] = [
        # Close acquisition of an indexed reference (mixed frame/adduct refs).
        _make_spectrum(
            "synth_query_000",
            jittered_mz,
            base.peaks.intensities * rng.uniform(0.9, 1.1, base.peaks.mz.size),
            float(base.get("precursor_mz")),
        ),
        # Neutral-loss shifted analogue: identical losses, disjoint m/z.
        _make_spectrum(
            "synth_query_001",
            [value + 50.0 for value in references[1].peaks.mz],
            references[1].peaks.intensities,
            float(references[1].get("precursor_mz")) + 50.0,
            adduct="[M+Na]+",
        ),
        # Duplicate chemical identity (synth_ref_002 / synth_ref_003).
        _make_spectrum(
            "synth_query_002",
            references[2].peaks.mz,
            references[2].peaks.intensities,
            float(references[2].get("precursor_mz")),
        ),
        # Duplicate precursor with disjoint fragments (synth_ref_004/005).
        _make_spectrum(
            "synth_query_003",
            [80.0, 110.0, 140.0, 170.0],
            [0.2, 0.5, 0.8, 1.0],
            float(references[4].get("precursor_mz")),
            ionmode="negative",
            adduct="[M-H]-",
        ),
        # Low-information spectrum (three peaks only).
        _make_spectrum(
            "synth_query_004",
            [90.0, 180.0, 270.0],
            [0.1, 0.4, 1.0],
            333.3,
        ),
    ]
    description = {
        "edge_cases": [
            "mixed_frames_and_adducts",
            "neutral_loss_shifted_analogue",
            "duplicate_chemical_identity_distinct_record_ids",
            "duplicate_precursor_disjoint_fragments",
            "low_information_three_peak_query",
        ],
        "duplicate_record_id_policy": "rejected_before_hnsw",
        "duplicate_record_ids_rejected": _duplicate_ids_rejected(),
    }
    return queries, references, description


def _duplicate_ids_rejected() -> bool:
    """Confirm the cascade rejects duplicate reference record IDs up front."""
    references = [
        _make_spectrum("dup_id", [100.0, 200.0, 300.0], [1.0, 1.0, 1.0], 400.0),
        _make_spectrum(
            "dup_id",
            [150.0, 250.0, 350.0],
            [1.0, 1.0, 1.0],
            500.0,
        ),
    ]
    query = _make_spectrum("dup_query", [100.0, 200.0, 300.0], [1.0, 1.0, 1.0], 400.0)
    config = SimilarityConfig(
        algorithm="cascade",
        cascade_stages=["cosine"],
        min_score=0.0,
        min_matched_peaks=1,
    )
    try:
        CascadeEngine(config).search(
            query_spectra=[query],
            reference_spectra=references,
            include_decoys=False,
        )
    except ValueError:
        return True
    return False


def build_development_cohort(
    cache: Path,
) -> tuple[list[Spectrum], list[Spectrum], dict[str, Any]]:
    """Rebuild the 20 development queries of the frozen diagnostic cohort.

    Uses only the pinned archive and the prespecified selection rules from
    :mod:`scripts.validation_benchmark.dataset`; no test query is included.

    Parameters
    ----------
    cache : Path
        Cache directory holding the verified MassBank archive (downloaded if
        absent).

    Returns
    -------
    tuple[list[Spectrum], list[Spectrum], dict[str, Any]]
        Development queries, full eligible Eawag reference library and
        provenance.
    """
    archive = dataset._fetch(cache)
    records, inventory = dataset._load_archive(archive)
    _, _, selection = dataset._select(records, development=20, test=100)

    by_key: dict[str, dict[str, list[dataset.Record]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for record in records:
        by_key[record.inchikey][record.metadata["laboratory"]].append(record)
    truths: dict[str, list[str]] = defaultdict(list)
    for key, labs in by_key.items():
        if "Athens_Univ" in labs and "Eawag" in labs:
            truths[key[:14]].append(key)

    queries: list[Spectrum] = []
    query_accessions: list[str] = []
    for position, group in enumerate(selection["development_groups"]):
        full_key = min(
            truths[group],
            key=lambda value: hashlib.sha256(
                ("massflow-mvb1-truth-v1|" + value).encode()
            ).hexdigest(),
        )
        query_record = min(
            by_key[full_key]["Athens_Univ"], key=lambda record: record.accession
        )
        query_accessions.append(query_record.accession)
        queries.append(query_record.spectrum(f"dev_query_{position:04d}", blind=True))
    library = [
        record.spectrum(record.accession)
        for record in records
        if record.metadata["laboratory"] == "Eawag"
    ]
    return (
        queries,
        library,
        {
            "dataset_id": "massbank-ae-diagnostic-v1-development",
            "source_commit": dataset.SOURCE_COMMIT,
            "source_archive_sha256": dataset.SOURCE_SHA256,
            "archive_path": str(archive),
            "inventory_counts": inventory["counts"],
            "development_groups": list(selection["development_groups"]),
            "query_accessions": query_accessions,
            "library_records": len(library),
        },
    )


def load_measured_cohort(
    query_path: Path,
    library_path: Path,
    expected_query_sha256: str | None = None,
    expected_library_sha256: str | None = None,
) -> tuple[list[Spectrum], list[Spectrum], dict[str, Any]]:
    """Load the frozen measured test cohort and verify pinned file hashes.

    Parameters
    ----------
    query_path : Path
        Frozen blinded query MGF.
    library_path : Path
        Frozen reference library MSP.
    expected_query_sha256, expected_library_sha256 : str or None, optional
        Pinned digests from ``benchmarks/massbank-v1/measured-2026-10-22``.

    Returns
    -------
    tuple[list[Spectrum], list[Spectrum], dict[str, Any]]
        Queries, references and provenance including verified hashes.
    """
    query_sha = sha256_file(query_path)
    library_sha = sha256_file(library_path)
    if expected_query_sha256 and query_sha != expected_query_sha256:
        raise ValueError(
            f"query.mgf SHA-256 mismatch: got {query_sha}, expected "
            f"{expected_query_sha256}"
        )
    if expected_library_sha256 and library_sha != expected_library_sha256:
        raise ValueError(
            f"library.msp SHA-256 mismatch: got {library_sha}, expected "
            f"{expected_library_sha256}"
        )
    queries = list(load_spectra(query_path))
    library = list(load_spectra(library_path))
    return (
        queries,
        library,
        {
            "dataset_id": "massbank-ae-diagnostic-v1-measured-test",
            "query_path": str(query_path),
            "library_path": str(library_path),
            "query_sha256": query_sha,
            "library_sha256": library_sha,
            "query_content_digest": corpus_digest(queries),
            "library_content_digest": corpus_digest(library),
            "query_records": len(queries),
            "library_records": len(library),
            "sweep_permitted": False,
        },
    )


def exhaustive_hits(
    queries: Sequence[Spectrum],
    references: Sequence[Spectrum],
    method: str,
    min_score: float,
    min_matched_peaks: int,
) -> dict[str, dict[str, float]]:
    """Score every query/reference pair and keep pairs meeting score gates.

    Parameters
    ----------
    queries, references : sequence of Spectrum
        Identical processed sets used for HNSW candidate retrieval.
    method : str
        ``"cosine"`` or ``"modified_cosine"``.
    min_score : float
        Lowest per-comparison score retained.
    min_matched_peaks : int
        Minimum matched peaks required.

    Returns
    -------
    dict[str, dict[str, float]]
        ``query_id -> {reference_id: score}`` for all gated exact hits.
    """
    config = SimilarityConfig(
        algorithm=method,
        ms1_tolerance=0.02,
        ms2_tolerance=0.02,
        min_score=min_score,
        min_matched_peaks=min_matched_peaks,
        enable_numba_prefilter=False,
    )
    results = SimilarityEngine(config).search(
        query_spectra=list(queries),
        reference_spectra=list(references),
        include_decoys=False,
        top_n=None,
    )
    hits: dict[str, dict[str, float]] = {str(q.get("id")): {} for q in queries}
    for row in results:
        if (
            float(row["score"]) >= min_score
            and int(row["matched_peaks"]) >= min_matched_peaks
        ):
            hits[str(row["query_id"])][str(row["reference_id"])] = float(row["score"])
    return hits


def evaluate_candidate_sets(
    query_ids: Sequence[str],
    exact_hits_by_query: dict[str, dict[str, float]],
    retrieved_by_query: dict[str, list[str]],
    thresholds: Sequence[float],
) -> dict[str, Any]:
    """Compare retrieved candidate ids with exact hit pairs per threshold.

    Parameters
    ----------
    query_ids : sequence of str
        Evaluated query ids in order.
    exact_hits_by_query : dict
        ``query_id -> {reference_id: score}`` from exhaustive scoring.
    retrieved_by_query : dict
        ``query_id -> list[reference_id]`` from approximate retrieval.
    thresholds : sequence of float
        Score thresholds to report separately.

    Returns
    -------
    dict[str, Any]
        Per-threshold aggregates and per-query missed eligible pairs.
    """
    threshold_reports: list[dict[str, Any]] = []
    for threshold in thresholds:
        per_query: list[dict[str, Any]] = []
        total_exact = 0
        total_retrieved = 0
        hit_queries = 0
        top_one_retrieved = 0
        for query_id in query_ids:
            exact_pairs = {
                reference_id: score
                for reference_id, score in exact_hits_by_query.get(query_id, {}).items()
                if score >= threshold
            }
            retrieved_list = list(dict.fromkeys(retrieved_by_query.get(query_id, [])))
            retrieved_set = set(retrieved_list)
            ordered = sorted(exact_pairs.items(), key=lambda item: (-item[1], item[0]))
            missed = [
                {
                    "reference_id": reference_id,
                    "exact_score": score,
                    "exact_rank": rank,
                }
                for rank, (reference_id, score) in enumerate(ordered, start=1)
                if reference_id not in retrieved_set
            ]
            retrieved_hits = len(exact_pairs) - len(missed)
            top_id = ordered[0][0] if ordered else None
            per_query.append(
                {
                    "query_id": query_id,
                    "exact_hits": len(exact_pairs),
                    "retrieved_hits": retrieved_hits,
                    "candidate_recall": (
                        retrieved_hits / len(exact_pairs) if exact_pairs else None
                    ),
                    "top1_exact_reference": top_id,
                    "top1_retrieved": (
                        None if top_id is None else top_id in retrieved_set
                    ),
                    "missed_pairs": missed,
                }
            )
            if exact_pairs:
                hit_queries += 1
                total_exact += len(exact_pairs)
                total_retrieved += retrieved_hits
                if top_id in retrieved_set:
                    top_one_retrieved += 1
        recalls = [
            row["candidate_recall"]
            for row in per_query
            if row["candidate_recall"] is not None
        ]
        threshold_reports.append(
            {
                "threshold": threshold,
                "queries_with_exact_hits": hit_queries,
                "exact_hit_pairs": total_exact,
                "retrieved_hit_pairs": total_retrieved,
                "micro_candidate_recall": (
                    total_retrieved / total_exact if total_exact else None
                ),
                "mean_query_candidate_recall": (
                    float(np.mean(recalls)) if recalls else None
                ),
                "top1_exact_hit_retrieved": top_one_retrieved,
                "top1_hit_recall": (
                    top_one_retrieved / hit_queries if hit_queries else None
                ),
                "per_query": per_query,
            }
        )
    return {"thresholds": threshold_reports}


def _hnsw_parameters(config: SimilarityConfig) -> dict[str, Any]:
    """Return the HNSW parameter block recorded in output provenance."""
    return {
        "m": config.hnsw_m,
        "ef_construction": config.hnsw_ef_construction,
        "ef_search": config.hnsw_ef_search,
        "candidates_per_query": config.hnsw_candidates_per_query,
        "bin_width": config.hnsw_bin_width,
        "mz_min": config.hnsw_mz_min,
        "mz_max": config.hnsw_mz_max,
        "random_seed": config.hnsw_random_seed,
    }


def measure_combination(
    queries: Sequence[Spectrum],
    references: Sequence[Spectrum],
    config: SimilarityConfig,
    methods: Sequence[str],
    thresholds: Sequence[float],
    min_matched_peaks: int,
    exact_hits_by_method: dict[str, dict[str, dict[str, float]]] | None = None,
    prebuilt_index: tuple[Any, np.ndarray] | None = None,
) -> dict[str, Any]:
    """Measure candidate/final-hit recall for one fixed HNSW configuration.

    Parameters
    ----------
    queries, references : sequence of Spectrum
        Identical processed sets for exhaustive and approximate paths.
    config : SimilarityConfig
        Cascade/HNSW configuration (bin width, k, ef_search, m, ef_construction).
    methods : sequence of str
        Exhaustive scoring methods to compare against.
    thresholds : sequence of float
        Score thresholds for candidate-hit accounting.
    min_matched_peaks : int
        Minimum matched peaks for an eligible exact hit.
    exact_hits_by_method : dict or None, optional
        Precomputed exhaustive hits keyed by method to avoid rescoring the
        full pair matrix for every sweep point.
    prebuilt_index : tuple or None, optional
        ``(index, query_vectors)`` reused across sweep points that share the
        same vectorization configuration.

    Returns
    -------
    dict[str, Any]
        Per-method recall reports, including per-query missed pairs.
    """
    query_ids = [str(query.get("id")) for query in queries]
    if prebuilt_index is not None:
        index, query_vectors = prebuilt_index
    else:
        vectors = hnsw_module.bin_spectra(
            references,
            bin_width=config.hnsw_bin_width,
            mz_min=config.hnsw_mz_min,
            mz_max=config.hnsw_mz_max,
        )
        index = hnsw_module.HNSWSpectralIndex.from_vectors(
            vectors,
            [str(reference.get("id")) for reference in references],
            m=config.hnsw_m,
            ef_construction=config.hnsw_ef_construction,
            random_seed=config.hnsw_random_seed,
            max_elements=max(len(references), config.hnsw_ef_search),
        )
        query_vectors = hnsw_module.bin_spectra(
            queries,
            bin_width=config.hnsw_bin_width,
            mz_min=config.hnsw_mz_min,
            mz_max=config.hnsw_mz_max,
        )
    k = min(config.hnsw_candidates_per_query, len(references))
    candidate_lists, _ = index.query(
        query_vectors, k=k, ef_search=config.hnsw_ef_search
    )
    retrieved_by_query = {
        query_id: [str(candidate) for candidate in candidates]
        for query_id, candidates in zip(query_ids, candidate_lists)
    }
    method_reports: list[dict[str, Any]] = []
    for method in methods:
        hits = (
            exact_hits_by_method[method]
            if exact_hits_by_method is not None
            else exhaustive_hits(
                queries, references, method, min(thresholds), min_matched_peaks
            )
        )
        method_reports.append(
            {
                "method": method,
                "exact_scoring": "exhaustive_production_engine",
                "approximate_candidate_retrieval_used": True,
                "exact_rescoring_scope": "retrieved_candidates_only",
                "recall_guarantee": "none",
                "evaluation": evaluate_candidate_sets(
                    query_ids, hits, retrieved_by_query, thresholds
                ),
            }
        )
    return {
        "hnsw_parameters": _hnsw_parameters(config),
        "retrieved_candidates_per_query": k,
        "methods": method_reports,
    }


def _config_from_arguments(arguments: argparse.Namespace) -> list[SimilarityConfig]:
    """Expand CLI sweep lists into valid configurations.

    Combinations with ``ef_search < k`` are invalid for hnswlib recall and are
    skipped; the production query API rejects them.
    """
    configurations: list[SimilarityConfig] = []
    for bin_width in arguments.bin_widths:
        for k in arguments.k_values:
            for ef_search in arguments.ef_search_values:
                if ef_search < k:
                    continue
                configurations.append(
                    SimilarityConfig(
                        algorithm="cascade",
                        cascade_stages=["cosine", "modified_cosine"],
                        hnsw_enabled=True,
                        hnsw_m=arguments.m,
                        hnsw_ef_construction=arguments.ef_construction,
                        hnsw_ef_search=ef_search,
                        hnsw_candidates_per_query=k,
                        hnsw_bin_width=bin_width,
                        hnsw_mz_min=arguments.mz_min,
                        hnsw_mz_max=arguments.mz_max,
                        hnsw_random_seed=arguments.random_seed,
                    )
                )
    return configurations


def parse_arguments(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """Parse command-line arguments for the recall diagnostic."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "command",
        choices=["measure"],
        help="measure recall against exhaustive scoring",
    )
    parser.add_argument(
        "--cohort",
        choices=["synthetic", "development", "measured"],
        default="synthetic",
    )
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--query-mgf", type=Path)
    parser.add_argument("--library-msp", type=Path)
    parser.add_argument("--expected-query-sha256")
    parser.add_argument("--expected-library-sha256")
    parser.add_argument("--methods", default=",".join(DEFAULT_METHODS))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bin-widths", type=float, nargs="+")
    parser.add_argument("--k-values", type=int, nargs="+")
    parser.add_argument("--ef-search-values", type=int, nargs="+")
    parser.add_argument("--thresholds", type=float, nargs="+")
    parser.add_argument(
        "--min-matched-peaks", type=int, default=DEFAULT_MIN_MATCHED_PEAKS
    )
    parser.add_argument("--m", type=int, default=32)
    parser.add_argument("--ef-construction", type=int, default=400)
    parser.add_argument("--mz-min", type=float, default=0.0)
    parser.add_argument("--mz-max", type=float, default=2000.0)
    parser.add_argument("--random-seed", type=int, default=42)
    return parser.parse_args(argv)


def measure(arguments: argparse.Namespace) -> dict[str, Any]:
    """Run the requested recall measurement and write JSON output."""
    defaults = SimilarityConfig(
        algorithm="cascade",
        cascade_stages=["cosine", "modified_cosine"],
        hnsw_enabled=True,
    )
    sweep_requested = any(
        value is not None
        for value in (
            arguments.bin_widths,
            arguments.k_values,
            arguments.ef_search_values,
            arguments.thresholds,
        )
    )
    if arguments.cohort == "measured":
        if sweep_requested:
            raise ValueError(
                "Parameter sweeps are permitted on development cohorts only; "
                "the frozen measured test cohort is evaluated at fixed defaults."
            )
        if arguments.query_mgf is None or arguments.library_msp is None:
            raise ValueError(
                "--cohort measured requires --query-mgf and --library-msp."
            )
        queries, references, cohort = load_measured_cohort(
            arguments.query_mgf,
            arguments.library_msp,
            arguments.expected_query_sha256,
            arguments.expected_library_sha256,
        )
        arguments.bin_widths = [defaults.hnsw_bin_width]
        arguments.k_values = [defaults.hnsw_candidates_per_query]
        arguments.ef_search_values = [defaults.hnsw_ef_search]
        arguments.m = defaults.hnsw_m
        arguments.ef_construction = defaults.hnsw_ef_construction
        arguments.mz_min = defaults.hnsw_mz_min
        arguments.mz_max = defaults.hnsw_mz_max
        arguments.random_seed = defaults.hnsw_random_seed
        arguments.thresholds = [defaults.min_score]
    elif arguments.cohort == "synthetic":
        queries, references, cohort = build_synthetic_cohort()
        cohort["sweep_permitted"] = True
    else:
        queries, references, cohort = build_development_cohort(arguments.cache)

    if not hnsw_module._HAS_HNSWLIB:
        raise RuntimeError(hnsw_module._HNSW_INSTALL_MSG)

    arguments.bin_widths = arguments.bin_widths or list(DEFAULT_SWEEP_BIN_WIDTHS)
    arguments.k_values = arguments.k_values or list(DEFAULT_SWEEP_K)
    arguments.ef_search_values = arguments.ef_search_values or list(
        DEFAULT_SWEEP_EF_SEARCH
    )
    arguments.thresholds = arguments.thresholds or list(DEFAULT_SWEEP_THRESHOLDS)
    methods = [
        method.strip() for method in arguments.methods.split(",") if method.strip()
    ]
    unknown_methods = set(methods) - set(DEFAULT_METHODS)
    if unknown_methods:
        raise ValueError(f"Unsupported methods: {sorted(unknown_methods)}")

    configurations = _config_from_arguments(arguments)
    exact_hits_by_method = {
        method: exhaustive_hits(
            queries,
            references,
            method,
            min(arguments.thresholds),
            arguments.min_matched_peaks,
        )
        for method in methods
    }
    index_cache: dict[tuple[Any, ...], tuple[Any, np.ndarray]] = {}
    combinations = []
    for config in configurations:
        cache_key = (
            config.hnsw_bin_width,
            config.hnsw_mz_min,
            config.hnsw_mz_max,
            config.hnsw_m,
            config.hnsw_ef_construction,
            config.hnsw_random_seed,
        )
        if cache_key not in index_cache:
            vectors = hnsw_module.bin_spectra(
                references,
                bin_width=config.hnsw_bin_width,
                mz_min=config.hnsw_mz_min,
                mz_max=config.hnsw_mz_max,
            )
            index = hnsw_module.HNSWSpectralIndex.from_vectors(
                vectors,
                [str(reference.get("id")) for reference in references],
                m=config.hnsw_m,
                ef_construction=config.hnsw_ef_construction,
                random_seed=config.hnsw_random_seed,
                max_elements=max(len(references), config.hnsw_ef_search),
            )
            query_vectors = hnsw_module.bin_spectra(
                queries,
                bin_width=config.hnsw_bin_width,
                mz_min=config.hnsw_mz_min,
                mz_max=config.hnsw_mz_max,
            )
            index_cache[cache_key] = (index, query_vectors)
        combinations.append(
            measure_combination(
                queries,
                references,
                config,
                methods,
                arguments.thresholds,
                arguments.min_matched_peaks,
                exact_hits_by_method=exact_hits_by_method,
                prebuilt_index=index_cache[cache_key],
            )
        )
    payload: dict[str, Any] = {
        "schema_version": 1,
        "study": "hnsw-recall-diagnostic",
        "issue": 130,
        "approximate_candidate_retrieval_used": True,
        "exact_rescoring_scope": "retrieved_candidates_only",
        "recall_guarantee": "none",
        "vector_precision": {
            "source_dtype": "float64",
            "hnswlib_boundary_dtype": "float32",
            "interface_conversion": "src/MassFlow/hnsw.py:add_items/query",
            "max_relative_rounding_error": hnsw_module.FLOAT32_RELATIVE_ROUNDING,
            "max_cosine_perturbation": hnsw_module.MAX_COSINE_PERTURBATION,
        },
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "hnswlib": _hnswlib_version(),
        },
        "cohort": cohort,
        "query_content_digest": corpus_digest(queries),
        "library_content_digest": corpus_digest(references),
        "thresholds": list(arguments.thresholds),
        "min_matched_peaks": arguments.min_matched_peaks,
        "combinations": combinations,
    }
    arguments.output.parent.mkdir(parents=True, exist_ok=True)
    arguments.output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def _hnswlib_version() -> str:
    """Return the installed hnswlib version string without importing faults."""
    try:
        import hnswlib  # type: ignore[import-not-found]

        return str(getattr(hnswlib, "__version__", "unknown"))
    except ImportError:
        return "not-installed"


def _main() -> None:
    """CLI entry point."""
    arguments = parse_arguments(sys.argv[1:])
    payload = measure(arguments)
    print(f"Wrote HNSW recall diagnostic to {arguments.output}")
    for combination in payload["combinations"]:
        params = combination["hnsw_parameters"]
        for method in combination["methods"]:
            for report in method["evaluation"]["thresholds"]:
                print(
                    f"{method['method']} bin={params['bin_width']} "
                    f"k={params['candidates_per_query']} "
                    f"ef={params['ef_search']} threshold={report['threshold']}: "
                    f"micro_recall={report['micro_candidate_recall']} "
                    f"top1_recall={report['top1_hit_recall']} "
                    f"missed={report['exact_hit_pairs'] - report['retrieved_hit_pairs']}"
                )


if __name__ == "__main__":
    _main()
