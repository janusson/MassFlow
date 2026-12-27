"""Spectral entropy similarity in the search engine and the declared domain.

All spectra below are SYNTHETIC. Expected scores are calculated in the test
from the published equations, never taken from the implementation. The
matching property test compares the production one-to-one rule with exhaustive
enumeration for small peak sets.
"""

import math

import numpy as np
import pytest
from matchms import Spectrum

from MassFlow.config import SimilarityConfig
from MassFlow.similarity import SimilarityEngine

pytestmark = pytest.mark.scientific


def spectrum(mz, intensity, *, identifier, precursor_mz=None, name=None):
    metadata = {"id": identifier}
    if precursor_mz is not None:
        metadata["precursor_mz"] = precursor_mz
    if name is not None:
        metadata["compound_name"] = name
    return Spectrum(
        mz=np.array(mz, dtype=np.float64),
        intensities=np.array(intensity, dtype=np.float64),
        metadata=metadata,
        metadata_harmonization=False,
    )


def engine(algorithm, **kwargs):
    settings = {
        "algorithm": algorithm,
        "min_score": 0.0,
        "min_matched_peaks": 0,
        "ms1_tolerance": 0.02,
        "ms2_tolerance": 0.02,
    }
    settings.update(kwargs)
    return SimilarityEngine(SimilarityConfig(**settings))


def _entropy(intensity):
    p = np.asarray(intensity, dtype=np.float64)
    p = p / p.sum()
    return float(-sum(value * math.log(value) for value in p if value > 0))


def _weighted(intensity):
    p = np.asarray(intensity, dtype=np.float64)
    p = p / p.sum()
    s = _entropy(p)
    w = 1.0 if s >= 3.0 else 0.25 + 0.25 * s
    q = p**w
    return q / q.sum(), s, w


def _expected_similarity(a, b, *, weighted):
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    a, b = a / a.sum(), b / b.sum()
    if weighted:
        a, _, _ = _weighted(a)
        b, _, _ = _weighted(b)
        sa, sb = _entropy(a), _entropy(b)
    else:
        sa, sb = _entropy(a), _entropy(b)
    # A and B share only their first peak here: 100.0 in both spectra.
    mixture = np.array([(a[0] + b[0]) / 2, a[1] / 2, b[1] / 2])
    sab = _entropy(mixture)
    return 1.0 - (2.0 * sab - sa - sb) / math.log(4.0)


def test_engine_matches_published_equations_weighted_and_unweighted():
    query = spectrum([100.0, 200.0], [9.0, 1.0], identifier="q", precursor_mz=300)
    reference = spectrum([100.0, 300.0], [1.0, 9.0], identifier="r", precursor_mz=300)
    expected_unweighted = _expected_similarity([9.0, 1.0], [1.0, 9.0], weighted=False)
    expected_weighted = _expected_similarity([9.0, 1.0], [1.0, 9.0], weighted=True)
    assert not math.isclose(expected_unweighted, expected_weighted, abs_tol=0.05)

    unweighted = engine("spectral_entropy", spectral_entropy_weighted=False).search(
        [query], [reference], include_decoys=False
    )[0]
    weighted = engine("spectral_entropy", spectral_entropy_weighted=True).search(
        [query], [reference], include_decoys=False
    )[0]
    assert math.isclose(unweighted["score"], expected_unweighted, rel_tol=1e-12)
    assert math.isclose(weighted["score"], expected_weighted, rel_tol=1e-12)
    assert unweighted["search_domain"] == "identity"
    assert unweighted["similarity_algorithm"] == "spectral_entropy"


def test_identity_domain_excludes_a_precursor_ineligible_candidate():
    query = spectrum([100.0], [1.0], identifier="q", precursor_mz=300)
    inside = spectrum([100.0], [1.0], identifier="in", precursor_mz=300.01)
    outside = spectrum([500.0], [1.0], identifier="out", precursor_mz=400)
    identity = engine("spectral_entropy", search_domain="identity").search(
        [query], [inside, outside], include_decoys=False
    )
    hybrid = engine("spectral_entropy", search_domain="hybrid").search(
        [query], [inside, outside], include_decoys=False
    )
    assert [row["reference_id"] for row in identity] == ["in"]
    assert {row["reference_id"] for row in hybrid} == {"in", "out"}
    outside_row = next(row for row in hybrid if row["reference_id"] == "out")
    # A computed zero, not an unevaluated pair: the matching was performed.
    assert outside_row["score"] == 0.0
    assert outside_row["matched_peaks"] == 0


def test_legacy_domains_are_preserved_and_explicit_hybrid_is_available():
    query = spectrum([100.0], [1.0], identifier="q", precursor_mz=300)
    inside = spectrum([100.0], [1.0], identifier="in", precursor_mz=300)
    outside = spectrum([100.0], [1.0], identifier="out", precursor_mz=400)
    legacy_cosine = engine("cosine").search(
        [query], [inside, outside], include_decoys=False
    )
    legacy_modified = engine("modified_cosine").search(
        [query], [inside, outside], include_decoys=False
    )
    hybrid_cosine = engine("cosine", search_domain="hybrid").search(
        [query], [inside, outside], include_decoys=False
    )
    assert [row["reference_id"] for row in legacy_cosine] == ["in"]
    assert {row["reference_id"] for row in legacy_modified} == {"in", "out"}
    assert {row["reference_id"] for row in hybrid_cosine} == {"in", "out"}
    assert SimilarityConfig(algorithm="cosine").effective_search_domain == "identity"
    assert (
        SimilarityConfig(algorithm="modified_cosine").effective_search_domain
        == "hybrid"
    )
    assert (
        SimilarityConfig(algorithm="spectral_entropy").effective_search_domain
        == "identity"
    )


def test_dense_peaks_are_matched_without_refusal_or_silent_merging():
    query = spectrum([100.005], [1.0], identifier="q", precursor_mz=300)
    reference = spectrum([100.0, 100.03], [3.0, 1.0], identifier="r", precursor_mz=300)
    result = engine("spectral_entropy").search(
        [query], [reference], include_decoys=False
    )[0]
    assert result["matched_peaks"] == 1
    payload = result["peak_assignments"]
    assert payload["status"] == "available"
    assert [
        (row["reference_peak_index"], row["query_peak_index"])
        for row in payload["assignments"]
    ] == [(0, 0)]
    assert payload["unmatched_reference_peak_indices"] == [1]


def test_undefined_spectrum_is_counted_not_reported_as_zero_similarity():
    query = spectrum([100.0], [1.0], identifier="q", precursor_mz=300)
    undefined = spectrum([100.0], [0.0], identifier="zero", precursor_mz=300)
    searched = engine("spectral_entropy", min_score=0.0, min_matched_peaks=0)
    results = searched.search([query], [undefined], include_decoys=False)
    assert results == []
    assert "spectral_entropy_undefined_pairs" in searched.degraded_mode_flags


def test_nonfinite_spectrum_is_counted_not_reported_as_zero_similarity():
    query = spectrum([100.0], [1.0], identifier="q", precursor_mz=300)
    for bad_mz, bad_intensity in (
        ([100.0, np.inf], [1.0, 1.0]),
        ([100.0, 200.0], [1.0, np.nan]),
        ([100.0, 200.0], [1.0, np.inf]),
    ):
        reference = spectrum(bad_mz, bad_intensity, identifier="bad", precursor_mz=300)
        searched = engine("spectral_entropy", min_score=0.0, min_matched_peaks=0)
        assert searched.search([query], [reference], include_decoys=False) == []
        assert "spectral_entropy_undefined_pairs" in searched.degraded_mode_flags


@pytest.mark.parametrize("algorithm", ["cosine", "modified_cosine"])
@pytest.mark.parametrize("search_domain", ["identity", "hybrid"])
def test_classical_undefined_reference_pairs_are_unscored_with_diagnostics(
    algorithm, search_domain
):
    query = spectrum([100.0], [1.0], identifier="q", precursor_mz=300)
    good = spectrum([100.0], [2.0], identifier="good", precursor_mz=300)
    zero = spectrum([100.0], [0.0], identifier="zero", precursor_mz=300)
    nonfinite = spectrum(
        [100.0, np.inf], [1.0, 1.0], identifier="nonfinite", precursor_mz=300
    )
    searched = engine(
        algorithm,
        search_domain=search_domain,
        min_score=0.0,
        min_matched_peaks=0,
        collect_retrieval_diagnostics=True,
    )
    results = searched.search([query], [good, zero, nonfinite], include_decoys=False)
    assert [(row["reference_id"], row["score"]) for row in results] == [("good", 1.0)]
    flag = f"{algorithm}_undefined_pairs"
    assert flag in searched.degraded_mode_flags
    failures = searched.retrieval_diagnostics["scoring_failures"]
    assert failures["algorithm"] == algorithm
    assert failures["candidate_pairs"] == 3
    assert failures["undefined_pairs"] == 2
    assert failures["undefined_reference_spectra"] == 2
    assert failures["undefined_query_spectra"] == 0
    assert failures["reasons"] == {
        "no positive intensity": 1,
        "non-finite m/z or intensity": 1,
    }
    assert failures["tolerance_da"] == pytest.approx(0.02)
    target = searched.retrieval_diagnostics["queries"]["q"]["target"]
    assert target["reference_pairs_total"] == 3
    assert target["prefilter_pairs"] == 3
    assert target["scored_pairs"] == 1
    assert target["score_threshold_pass_pairs"] == 1
    assert sum(target["score_distribution"]["counts"]) == 1


@pytest.mark.parametrize("algorithm", ["cosine", "modified_cosine"])
@pytest.mark.parametrize("search_domain", ["identity", "hybrid"])
def test_classical_undefined_query_is_not_returned_as_zero(algorithm, search_domain):
    query = spectrum([100.0], [0.0], identifier="q", precursor_mz=300)
    reference = spectrum([100.0], [1.0], identifier="r", precursor_mz=300)
    searched = engine(
        algorithm,
        search_domain=search_domain,
        min_score=0.0,
        min_matched_peaks=0,
        collect_retrieval_diagnostics=True,
    )
    assert searched.search([query], [reference], include_decoys=False) == []
    assert f"{algorithm}_undefined_pairs" in searched.degraded_mode_flags
    failures = searched.retrieval_diagnostics["scoring_failures"]
    assert failures["undefined_pairs"] == 1
    assert failures["undefined_query_spectra"] == 1
    assert failures["undefined_reference_spectra"] == 0


@pytest.mark.parametrize("algorithm", ["cosine", "modified_cosine"])
@pytest.mark.parametrize("search_domain", ["identity", "hybrid"])
def test_empty_spectra_keep_classical_zero_score_behaviour(algorithm, search_domain):
    query = spectrum([100.0], [1.0], identifier="q", precursor_mz=300)
    empty = spectrum([], [], identifier="empty", precursor_mz=300)
    reference = spectrum([100.0], [1.0], identifier="r", precursor_mz=300)
    searched = engine(
        algorithm, search_domain=search_domain, min_score=0.0, min_matched_peaks=0
    )
    empty_reference_results = searched.search([query], [empty], include_decoys=False)
    assert len(empty_reference_results) == 1
    assert empty_reference_results[0]["reference_id"] == "empty"
    assert empty_reference_results[0]["score"] == 0.0
    assert empty_reference_results[0]["matched_peaks"] == 0
    assert f"{algorithm}_undefined_pairs" not in searched.degraded_mode_flags

    empty_query_results = searched.search([empty], [reference], include_decoys=False)
    assert len(empty_query_results) == 1
    assert empty_query_results[0]["reference_id"] == "r"
    assert empty_query_results[0]["score"] == 0.0
    assert empty_query_results[0]["matched_peaks"] == 0
    assert f"{algorithm}_undefined_pairs" not in searched.degraded_mode_flags


@pytest.mark.parametrize("algorithm", ["cosine", "modified_cosine"])
def test_classical_zero_intensity_peak_alongside_positive_peak_is_defined(algorithm):
    query = spectrum([100.0], [1.0], identifier="q", precursor_mz=300)
    reference = spectrum([100.0, 200.0], [2.0, 0.0], identifier="r", precursor_mz=300)
    searched = engine(
        algorithm, min_score=0.0, min_matched_peaks=0, search_domain="identity"
    )
    results = searched.search([query], [reference], include_decoys=False)
    assert len(results) == 1
    assert results[0]["score"] == pytest.approx(1.0)
    assert results[0]["matched_peaks"] == 1
    assert f"{algorithm}_undefined_pairs" not in searched.degraded_mode_flags


@pytest.mark.parametrize("algorithm", ["cosine", "modified_cosine"])
def test_classical_batch_score_maps_undefined_to_nan_and_empty_to_zero(algorithm):
    query = spectrum([100.0], [1.0], identifier="q", precursor_mz=300)
    good = spectrum([100.0], [2.0], identifier="good", precursor_mz=300)
    zero = spectrum([100.0], [0.0], identifier="zero", precursor_mz=300)
    nonfinite = spectrum([100.0], [np.inf], identifier="nonfinite", precursor_mz=300)
    empty = spectrum([], [], identifier="empty", precursor_mz=300)
    searched = engine(algorithm, min_score=0.0, min_matched_peaks=0)
    scores = searched.batch_score(
        [query, query, query, query], [good, zero, nonfinite, empty]
    )
    assert scores[0] == pytest.approx(1.0)
    assert np.isnan(scores[1])
    assert np.isnan(scores[2])
    assert scores[3] == 0.0


def test_assignment_contributions_reproduce_the_reported_score():
    query = spectrum(
        [100.0, 150.0, 200.0], [3.0, 1.0, 2.0], identifier="q", precursor_mz=300
    )
    reference = spectrum(
        [100.004, 200.0, 250.0], [1.0, 4.0, 1.0], identifier="r", precursor_mz=300
    )
    result = engine("spectral_entropy").search(
        [query], [reference], include_decoys=False
    )[0]
    payload = result["peak_assignments"]
    assert payload["status"] == "available"
    assert payload["score_reproduced"] is True
    assert math.isclose(
        sum(row["score_contribution"] for row in payload["assignments"]),
        payload["reconstructed_score"],
        rel_tol=1e-12,
        abs_tol=1e-12,
    )
    assert math.isclose(
        payload["reported_score"], payload["reconstructed_score"], abs_tol=1e-12
    )
    assert len(payload["assignments"]) == result["matched_peaks"] == 2
    assert all(row["shifted"] is False for row in payload["assignments"])


def test_assignment_generation_is_bounded_per_query():
    query = spectrum([100.0], [1.0], identifier="q", precursor_mz=300)
    references = [
        spectrum([100.0], [1.0], identifier="r1", precursor_mz=300),
        spectrum([100.0, 200.0], [1.0, 1.0], identifier="r2", precursor_mz=300),
    ]
    results = engine("spectral_entropy", peak_assignment_top_n=1).search(
        [query], references, include_decoys=False
    )
    assert results[0]["peak_assignments"]["status"] == "available"
    assert results[1]["peak_assignments"]["status"] == "not_generated"


def _brute_force_max_cardinality(a, b, tolerance):
    """Maximum number of one-to-one pairs, by exhaustive backtracking."""
    best = 0
    used_b = set()

    def visit(i, count):
        nonlocal best
        if i == len(a):
            best = max(best, count)
            return
        visit(i + 1, count)
        for j, value in enumerate(b):
            if j not in used_b and abs(a[i] - value) <= tolerance:
                used_b.add(j)
                visit(i + 1, count + 1)
                used_b.remove(j)

    visit(0, 0)
    return best


def test_one_to_one_matching_is_maximum_cardinality_and_deterministic():
    from MassFlow.spectral_entropy import match_peaks_one_to_one

    rng = np.random.default_rng(20261212)
    for _ in range(200):
        size_a, size_b = rng.integers(1, 6, size=2)
        a = np.sort(rng.uniform(99.0, 101.0, size=size_a))
        b = np.sort(rng.uniform(99.0, 101.0, size=size_b))
        tolerance = float(rng.uniform(0.001, 0.05))
        pairs = match_peaks_one_to_one(a, b, tolerance)
        assert len({i for i, _ in pairs}) == len(pairs)
        assert len({j for _, j in pairs}) == len(pairs)
        assert all(abs(a[i] - b[j]) <= tolerance for i, j in pairs)
        assert len(pairs) == _brute_force_max_cardinality(a, b, tolerance)
        assert pairs == match_peaks_one_to_one(a, b, tolerance)


def test_tolerance_boundary_is_inclusive():
    from MassFlow.spectral_entropy import match_peaks_one_to_one

    tolerance = 0.02
    inside = match_peaks_one_to_one(
        np.array([100.0]), np.array([100.0 + tolerance]), tolerance
    )
    just_outside = np.nextafter(100.0 + tolerance, np.inf)
    outside = match_peaks_one_to_one(
        np.array([100.0]), np.array([just_outside]), tolerance
    )
    assert inside == ((0, 0),)
    assert outside == ()


def test_entropy_noise_threshold_is_applied_as_stated():
    query = spectrum([100.0, 200.0], [100.0, 0.5], identifier="q", precursor_mz=300)
    reference = spectrum([100.0, 200.0], [100.0, 0.5], identifier="r", precursor_mz=300)
    kept = engine("spectral_entropy", spectral_entropy_noise_threshold=0.0).search(
        [query], [reference], include_decoys=False
    )[0]
    removed = engine("spectral_entropy", spectral_entropy_noise_threshold=0.01).search(
        [query], [reference], include_decoys=False
    )[0]
    assert kept["matched_peaks"] == 2
    assert removed["matched_peaks"] == 1
    assert removed["peak_assignments"]["noise_threshold"] == 0.01


def test_assignment_payload_survives_csv_export(tmp_path):
    import json

    import polars as pl

    from MassFlow.io import save_match_results

    query = spectrum([100.0, 200.0], [1.0, 1.0], identifier="q", precursor_mz=300)
    reference = spectrum(
        [100.0, 200.0], [1.0, 1.0], identifier="r", precursor_mz=300, name="std"
    )
    results = engine("spectral_entropy").search(
        [query], [reference], include_decoys=False
    )
    output = tmp_path / "results.csv"
    save_match_results(results, output, query_spectra=[query])
    frame = pl.read_csv(output)
    payload = json.loads(frame["peak_assignments"][0])
    assert payload["status"] == "available"
    assert payload["score_reproduced"] is True
    assert payload["search_domain"] == "identity"
    assert len(payload["assignments"]) == 2


def test_provenance_semantics_record_the_effective_domain_and_entropy_parameters():
    semantics = SimilarityConfig(
        algorithm="spectral_entropy",
        search_domain="hybrid",
        spectral_entropy_weighted=False,
        spectral_entropy_noise_threshold=0.02,
    ).search_semantics()
    assert semantics["algorithm"] == "spectral_entropy"
    assert semantics["search_domain_setting"] == "hybrid"
    assert semantics["effective_search_domain"] == "hybrid"
    assert semantics["spectral_entropy"] == {
        "reference": "Li et al., Nat. Methods 18, 1524-1531 (2021)",
        "weighted": False,
        "noise_threshold": 0.02,
        "matching": "deterministic one-to-one within fragment tolerance",
    }
    legacy = SimilarityConfig(algorithm="modified_cosine").search_semantics()
    assert legacy["search_domain_setting"] is None
    assert legacy["effective_search_domain"] == "hybrid"


def test_search_domain_and_entropy_validation():
    with pytest.raises(ValueError, match="search_domain"):
        SimilarityConfig(algorithm="spec2vec", search_domain="identity")
    with pytest.raises(ValueError, match="positive finite ms2_tolerance"):
        SimilarityConfig(algorithm="spectral_entropy", ms2_tolerance=0.0)
    with pytest.raises(ValueError, match="peak_assignment_top_n"):
        SimilarityConfig(peak_assignment_top_n=-1)
    with pytest.raises(ValueError, match="spectral_entropy_noise_threshold"):
        SimilarityConfig(spectral_entropy_noise_threshold=1.0)


@pytest.mark.parametrize(
    ("domain", "bad_precursor"),
    [
        ("identity", None),
        ("identity", float("nan")),
        ("identity", 0.0),
        ("identity", -5.0),
        ("identity", "not-a-number"),
        ("identity", np.int64(300)),
        ("hybrid", None),
        ("hybrid", float("nan")),
        ("hybrid", float("inf")),
        ("hybrid", 0.0),
        ("hybrid", -5.0),
        ("hybrid", "not-a-number"),
        ("hybrid", np.int64(300)),
        ("hybrid", np.float32(300)),
    ],
)
def test_modified_cosine_reference_with_invalid_precursor_is_undefined_not_crash(
    domain, bad_precursor
):
    """Missing/invalid reference precursor is unscored, not a matchms crash.

    The reference is a candidate in both domains (identity bypasses the window
    for missing/non-positive reference values), but modified cosine cannot
    align fragments without two valid positive precursor m/z values.
    """
    query = spectrum([100.0, 150.0], [1.0, 2.0], identifier="q", precursor_mz=300.0)
    reference = spectrum(
        [100.0, 150.0], [1.0, 2.0], identifier="r", precursor_mz=bad_precursor
    )
    searched = engine(
        "modified_cosine",
        search_domain=domain,
        collect_retrieval_diagnostics=True,
    )
    assert searched.search([query], [reference], include_decoys=False) == []
    assert "modified_cosine_undefined_pairs" in searched.degraded_mode_flags
    failures = searched.retrieval_diagnostics["scoring_failures"]
    assert failures["candidate_pairs"] == 1
    assert failures["undefined_pairs"] == 1
    assert failures["undefined_reference_spectra"] == 1
    assert failures["undefined_query_spectra"] == 0
    assert sum(failures["reasons"].values()) == 1


@pytest.mark.parametrize(
    ("domain", "bad_precursor"),
    [
        ("identity", None),
        ("identity", float("nan")),
        ("identity", "not-a-number"),
        ("hybrid", None),
        ("hybrid", float("nan")),
        ("hybrid", float("inf")),
        ("hybrid", 0.0),
        ("hybrid", -5.0),
        ("hybrid", "not-a-number"),
    ],
)
def test_modified_cosine_query_with_invalid_precursor_is_undefined_not_crash(
    domain, bad_precursor
):
    query = spectrum(
        [100.0, 150.0], [1.0, 2.0], identifier="q", precursor_mz=bad_precursor
    )
    reference = spectrum([100.0, 150.0], [1.0, 2.0], identifier="r", precursor_mz=300.0)
    searched = engine(
        "modified_cosine",
        search_domain=domain,
        collect_retrieval_diagnostics=True,
    )
    assert searched.search([query], [reference], include_decoys=False) == []
    assert "modified_cosine_undefined_pairs" in searched.degraded_mode_flags
    failures = searched.retrieval_diagnostics["scoring_failures"]
    assert failures["candidate_pairs"] == 1
    assert failures["undefined_pairs"] == 1
    assert failures["undefined_query_spectra"] == 1
    assert failures["undefined_reference_spectra"] == 0
    assert sum(failures["reasons"].values()) == 1


@pytest.mark.parametrize("domain", ["identity", "hybrid"])
def test_modified_cosine_scores_defined_pairs_and_counts_missing_precursor(domain):
    query = spectrum([100.0, 150.0], [1.0, 2.0], identifier="q", precursor_mz=300.0)
    good = spectrum([100.0, 150.0], [1.0, 2.0], identifier="good", precursor_mz=300.0)
    missing = spectrum([100.0, 150.0], [1.0, 2.0], identifier="missing")
    searched = engine(
        "modified_cosine",
        search_domain=domain,
        collect_retrieval_diagnostics=True,
    )
    results = searched.search([query], [good, missing], include_decoys=False)
    assert [row["reference_id"] for row in results] == ["good"]
    assert results[0]["score"] == pytest.approx(1.0)
    assert "modified_cosine_undefined_pairs" in searched.degraded_mode_flags
    target = searched.retrieval_diagnostics["queries"]["q"]["target"]
    assert target["reference_pairs_total"] == 2
    assert target["scored_pairs"] == 1
    assert searched.retrieval_diagnostics["scoring_failures"]["undefined_pairs"] == 1


@pytest.mark.parametrize("algorithm", ["cosine", "spectral_entropy"])
@pytest.mark.parametrize("domain", ["identity", "hybrid"])
def test_non_modified_cosine_scoring_keeps_missing_precursor_defined(algorithm, domain):
    query = spectrum([100.0, 150.0], [1.0, 2.0], identifier="q", precursor_mz=300.0)
    reference = spectrum([100.0, 150.0], [1.0, 2.0], identifier="r")
    searched = engine(algorithm, search_domain=domain)
    results = searched.search([query], [reference], include_decoys=False)
    assert len(results) == 1
    assert results[0]["score"] == pytest.approx(1.0)
    assert f"{algorithm}_undefined_pairs" not in searched.degraded_mode_flags


def test_modified_cosine_batch_score_maps_missing_precursor_to_nan():
    query = spectrum([100.0, 150.0], [1.0, 2.0], identifier="q", precursor_mz=300.0)
    good = spectrum([100.0, 150.0], [1.0, 2.0], identifier="good", precursor_mz=300.0)
    missing = spectrum([100.0, 150.0], [1.0, 2.0], identifier="missing")
    searched = engine("modified_cosine", search_domain="hybrid")
    scores = searched.batch_score([query, query], [good, missing])
    assert scores[0] == pytest.approx(1.0)
    assert np.isnan(scores[1])
    assert "modified_cosine_undefined_pairs" in searched.degraded_mode_flags


@pytest.mark.parametrize("weighted", [False, True])
def test_engine_scores_extreme_finite_intensity_scale_without_overflow(weighted):
    """A finite intensity scale whose sum overflows remains searchable."""
    scale = 1e308
    extreme_query = spectrum(
        [100.0, 200.0], [1.0 * scale, 1.2 * scale], identifier="q", precursor_mz=300
    )
    extreme_reference = spectrum(
        [100.004, 200.0], [0.8 * scale, 1.1 * scale], identifier="r", precursor_mz=300
    )
    ordinary_query = spectrum(
        [100.0, 200.0], [1.0, 1.2], identifier="q", precursor_mz=300
    )
    ordinary_reference = spectrum(
        [100.004, 200.0], [0.8, 1.1], identifier="r", precursor_mz=300
    )
    extreme = engine("spectral_entropy", spectral_entropy_weighted=weighted).search(
        [extreme_query], [extreme_reference], include_decoys=False
    )[0]
    ordinary = engine("spectral_entropy", spectral_entropy_weighted=weighted).search(
        [ordinary_query], [ordinary_reference], include_decoys=False
    )[0]

    assert extreme["score"] == pytest.approx(ordinary["score"], rel=1e-12, abs=1e-15)
    assert extreme["matched_peaks"] == ordinary["matched_peaks"] == 2
    assert extreme["peak_assignments"]["score_reproduced"] is True
