"""Independent constants and analytic references; no experimental evidence.

See docs/scientific-verification.md for provenance, tolerance budgets, and scope.
Expectations never call pyteomics or MassFlow helpers. Decimal mass sums,
closed-form binomial probabilities, and vector geometry supply the oracles.
"""

from __future__ import annotations

from decimal import Decimal, localcontext
from itertools import product
import json
import math
from pathlib import Path
from typing import Literal, TypedDict, cast

from matchms import Spectrum
import numpy as np
import pytest

from MassFlow.cheminformatics import (
    calculate_isotopic_envelope,
    calculate_theoretical_mass,
    get_isotopic_distribution,
)
from MassFlow.config import SimilarityConfig
from MassFlow.models import MolecularStructure, SpectrumMetadata
from MassFlow.similarity import SimilarityEngine, calculate_mass_error_ppm

try:
    from rdkit import Chem

    _HAS_RDKIT = Chem is not None
except ImportError:
    _HAS_RDKIT = False

pytestmark = [pytest.mark.core, pytest.mark.scientific]


class MoleculeReference(TypedDict):
    name: str
    formula: str
    counts: dict[str, int]
    smiles: str


class AdductReference(TypedDict):
    notation: str
    added_atoms: dict[str, int]
    charge: int


class ReferenceTable(TypedDict):
    electron_mass: str
    isotopes: dict[str, dict[str, str]]
    molecules: list[MoleculeReference]
    adducts: list[AdductReference]
    tolerances: dict[str, str]


REFERENCE = cast(
    ReferenceTable,
    json.loads(
        (Path(__file__).parent / "fixtures/verification/nist-2026-10.json").read_text()
    ),
)
MASS_ABS_TOLERANCE_DA = float(REFERENCE["tolerances"]["formula_mass_da"])
ISOTOPE_ABUNDANCE_ABS_TOLERANCE = float(
    REFERENCE["tolerances"]["isotope_relative_abundance"]
)
Algorithm = Literal["cosine", "modified_cosine"]


def _atomic_sum(counts: dict[str, int]) -> Decimal:
    """Sum independently transcribed atomic constants, without formula parsing."""
    return sum(
        (
            Decimal(REFERENCE["isotopes"][atom]["mass"]) * n
            for atom, n in counts.items()
        ),
        Decimal(0),
    )


@pytest.mark.parametrize("molecule", REFERENCE["molecules"], ids=lambda m: m["name"])
@pytest.mark.parametrize("adduct", REFERENCE["adducts"], ids=lambda a: a["notation"])
def test_formula_adduct_mass_against_nist_decimal_arithmetic(
    molecule: MoleculeReference, adduct: AdductReference
) -> None:
    """Catch wrong atom counts, charge division, or electron correction sign."""
    charge = adduct["charge"]
    with localcontext() as context:
        context.prec = 40
        expected = (
            _atomic_sum(molecule["counts"])
            + _atomic_sum(adduct["added_atoms"])
            - charge * Decimal(REFERENCE["electron_mass"])
        ) / abs(charge)
    actual = calculate_theoretical_mass(
        formula=molecule["formula"], adduct=adduct["notation"]
    )
    assert actual == pytest.approx(float(expected), rel=0, abs=MASS_ABS_TOLERANCE_DA)


@pytest.mark.skipif(not _HAS_RDKIT, reason="RDKit not installed")
@pytest.mark.parametrize(
    "molecule",
    [m for m in REFERENCE["molecules"] if m["smiles"]],
    ids=lambda m: m["name"],
)
@pytest.mark.parametrize("adduct", REFERENCE["adducts"], ids=lambda a: a["notation"])
def test_smiles_adduct_mass_against_nist_decimal_arithmetic(
    molecule: MoleculeReference, adduct: AdductReference
) -> None:
    """Catch formula extraction errors in the optional structure input path."""
    expected = (
        _atomic_sum(molecule["counts"])
        + _atomic_sum(adduct["added_atoms"])
        - adduct["charge"] * Decimal(REFERENCE["electron_mass"])
    ) / abs(adduct["charge"])
    actual = calculate_theoretical_mass(
        smiles=molecule["smiles"], adduct=adduct["notation"]
    )
    assert actual == pytest.approx(float(expected), rel=0, abs=MASS_ABS_TOLERANCE_DA)


@pytest.mark.parametrize("charge", [1, 2, 3])
def test_carbon13_mass_shift_divides_by_charge(charge: int) -> None:
    """Catch isotope shift reported in neutral Da rather than ion m/z."""
    adduct = "[M+H]+" if charge == 1 else f"[M+{charge}H]{charge}+"
    light = calculate_theoretical_mass(formula="C6H6", adduct=adduct)
    heavy = calculate_theoretical_mass(formula="C[13]6H6", adduct=adduct)
    assert light is not None and heavy is not None
    expected = (
        Decimal(6)
        * (Decimal(REFERENCE["isotopes"]["C13"]["mass"]) - Decimal(12))
        / charge
    )
    assert heavy - light == pytest.approx(float(expected), rel=0, abs=1e-7)


@pytest.mark.parametrize("element,base_peak", [("Cl", 1), ("Br", 3)])
@pytest.mark.parametrize("atom_count", [1, 2, 6])
def test_halogen_envelope_against_closed_form_binomial(
    element: str, base_peak: int, atom_count: int
) -> None:
    """Catch M-forced normalization, wrong isotope abundance, or mass spacing."""
    isotope = REFERENCE["isotopes"][element]
    light_mass = Decimal(isotope["mass"])
    heavy_mass = Decimal(isotope["heavy_mass"])
    light_probability = Decimal(isotope["light_abundance"])
    heavy_probability = Decimal(isotope["heavy_abundance"])
    probabilities = [
        Decimal(math.comb(atom_count, k))
        * light_probability ** (atom_count - k)
        * heavy_probability**k
        for k in range(atom_count + 1)
    ]
    expected_masses = [
        float((atom_count - k) * light_mass + k * heavy_mass)
        for k in range(atom_count + 1)
    ]
    expected_abundances = [float(p / max(probabilities)) for p in probabilities]
    formula = f"{element}{atom_count}"
    mass_tolerance_key = (
        "chlorine_isotope_mass_da" if element == "Cl" else "bromine_isotope_mass_da"
    )
    for actual in (
        get_isotopic_distribution(formula=formula, threshold=0),
        calculate_isotopic_envelope(formula=formula, max_isopeaks=atom_count + 1),
    ):
        assert len(actual) == atom_count + 1
        masses, abundances = zip(*actual)
        assert masses == pytest.approx(
            expected_masses,
            rel=0,
            abs=float(REFERENCE["tolerances"][mass_tolerance_key]),
        )
        assert abundances == pytest.approx(
            expected_abundances, rel=0, abs=ISOTOPE_ABUNDANCE_ABS_TOLERANCE
        )
        if atom_count == 6:
            assert int(np.argmax(abundances)) == base_peak
            assert abundances[0] < 1


@pytest.mark.parametrize(
    "measured,theoretical,expected",
    [
        ("101", "100", "10000"),
        ("99", "100", "10000"),
        ("100", "101", "9900.990099009900990099009901"),
    ],
)
def test_ppm_uses_theoretical_denominator(
    measured: str, theoretical: str, expected: str
) -> None:
    """Catch a denominator swap that near-identical masses can conceal."""
    actual = calculate_mass_error_ppm(float(measured), float(theoretical))
    assert actual == pytest.approx(float(Decimal(expected)), rel=1e-14)


@pytest.mark.parametrize("scale", [0.125, 1.0, 32.0])
def test_ppm_is_invariant_under_common_mass_scale(scale: float) -> None:
    """Catch ppm returned as an unnormalized absolute mass difference."""
    assert calculate_mass_error_ppm(101 * scale, 100 * scale) == 10000


@pytest.mark.parametrize("missing_measured", [True, False])
def test_missing_ppm_operand_stays_nan(missing_measured: bool) -> None:
    """Catch replacing missing scientific values with a zero mass/error."""
    measured, theoretical = (math.nan, 100.0) if missing_measured else (100.0, math.nan)
    assert math.isnan(calculate_mass_error_ppm(measured, theoretical))


@pytest.mark.parametrize(
    "error_ppm,accepted", [(4.9, True), (5.1, False), (-4.9, True), (-5.1, False)]
)
def test_formula_precursor_obeys_repository_five_ppm_policy(
    error_ppm: float, accepted: bool
) -> None:
    """Catch omitted policy validation or use of signed rather than absolute error."""
    caffeine = REFERENCE["molecules"][0]
    theoretical = (
        _atomic_sum(caffeine["counts"])
        + _atomic_sum({"H": 1})
        - Decimal(REFERENCE["electron_mass"])
    )
    measured = theoretical * (1 + Decimal(str(error_ppm)) / Decimal(1_000_000))
    metadata = SpectrumMetadata(
        spectrum_id="constructed-caffeine-policy-case",
        precursor_mz=float(measured),
        charge=1,
        adduct="[M+H]+",
        molecule=MolecularStructure(formula=caffeine["formula"]),
    )
    assert metadata.is_physically_valid is accepted


def _spectrum(
    mask: int, *, shift: float = 0, scale: float = 1, precursor: float = 200
) -> Spectrum:
    """Construct three widely spaced bins with unique possible assignments."""
    indices = [i for i in range(3) if mask & (1 << i)]
    return Spectrum(
        mz=np.array([20 * (i + 1) + shift for i in indices], dtype=np.float64),
        intensities=np.array([(i + 1) * scale for i in indices], dtype=np.float64),
        metadata={"id": str(mask), "precursor_mz": precursor, "retention_time": 60.0},
    )


def _score(
    algorithm: Algorithm, query: Spectrum, reference: Spectrum
) -> tuple[float, int]:
    """Run the public search path without decoys or match-count censoring."""
    engine = SimilarityEngine(
        SimilarityConfig(
            algorithm=algorithm, ms2_tolerance=0.001, min_score=0, min_matched_peaks=0
        )
    )
    hits = engine.search([query], [reference], min_score=0, include_decoys=False)
    assert len(hits) == 1
    return float(hits[0]["score"]), int(hits[0]["matched_peaks"])


@pytest.mark.parametrize("algorithm", ["cosine", "modified_cosine"])
@pytest.mark.parametrize(
    "query_mask,reference_mask", list(product(range(1, 8), repeat=2))
)
def test_exhaustive_unique_matches_against_decimal_vector_geometry(
    algorithm: Algorithm, query_mask: int, reference_mask: int
) -> None:
    """Catch missing unique matches, wrong score normalization, or peak counts."""
    query = _spectrum(
        query_mask,
        shift=10 if algorithm == "modified_cosine" else 0,
        precursor=210 if algorithm == "modified_cosine" else 200,
    )
    reference = _spectrum(reference_mask)
    query_vector = [
        Decimal(i + 1) if query_mask & (1 << i) else Decimal(0) for i in range(3)
    ]
    reference_vector = [
        Decimal(i + 1) if reference_mask & (1 << i) else Decimal(0) for i in range(3)
    ]
    with localcontext() as context:
        context.prec = 40
        dot_product = sum(q * r for q, r in zip(query_vector, reference_vector))
        norm_product = (
            sum((q * q for q in query_vector), Decimal(0)).sqrt()
            * sum((r * r for r in reference_vector), Decimal(0)).sqrt()
        )
        expected_score = float(dot_product / norm_product)
    score, matched_peaks = _score(algorithm, query, reference)
    assert score == pytest.approx(expected_score, rel=0, abs=2e-14)
    assert matched_peaks == (query_mask & reference_mask).bit_count()


@pytest.mark.parametrize("algorithm", ["cosine", "modified_cosine"])
@pytest.mark.parametrize(
    "query_scale,reference_scale", [(0.125, 3), (3, 0.125), (1000, 0.001)]
)
def test_score_scaling_symmetry_translation_and_input_immutability(
    algorithm: Algorithm, query_scale: float, reference_scale: float
) -> None:
    """Catch input mutation, asymmetric scoring, scale dependence, or precision loss."""
    query = _spectrum(7, scale=query_scale)
    reference = _spectrum(5, scale=reference_scale)
    snapshots = [
        (s.peaks.mz.copy(), s.peaks.intensities.copy(), s.metadata)
        for s in (query, reference)
    ]
    # The shared bins carry products 1 and 9; squared norms are 14 and 10.
    expected = float(Decimal(10) / (Decimal(14) * Decimal(10)).sqrt())
    score, matched_peaks = _score(algorithm, query, reference)
    reverse_score, reverse_matches = _score(algorithm, reference, query)
    translated_score, translated_matches = _score(
        algorithm,
        _spectrum(7, shift=0.123456789, scale=query_scale, precursor=200.123456789),
        _spectrum(5, shift=0.123456789, scale=reference_scale, precursor=200.123456789),
    )
    assert score == pytest.approx(expected, rel=0, abs=2e-14)
    assert (reverse_score, translated_score) == pytest.approx(
        (score, score), rel=0, abs=2e-14
    )
    assert (matched_peaks, reverse_matches, translated_matches) == (2, 2, 2)
    for spectrum, (masses, intensities, metadata) in zip((query, reference), snapshots):
        assert spectrum.peaks.mz.dtype == np.float64
        assert spectrum.peaks.intensities.dtype == np.float64
        np.testing.assert_array_equal(spectrum.peaks.mz, masses)
        np.testing.assert_array_equal(spectrum.peaks.intensities, intensities)
        assert spectrum.metadata == metadata


def test_search_keeps_missing_precursor_missing_without_mutating_input() -> None:
    """Catch zero substitution or mutation at the search result boundary."""
    query = Spectrum(
        mz=np.array([20.000000123, 40.000000456], dtype=np.float64),
        intensities=np.array([0.5, 1], dtype=np.float64),
        metadata={"id": "missing-precursor"},
    )
    metadata_before = query.metadata
    engine = SimilarityEngine(
        SimilarityConfig(algorithm="cosine", min_score=0, min_matched_peaks=0)
    )
    results = engine.search([query], [_spectrum(3)], min_score=0, include_decoys=False)
    assert len(results) == 1
    assert results[0]["query_precursor_mz"] is None
    assert query.get("precursor_mz") is None
    assert query.metadata == metadata_before
    np.testing.assert_array_equal(query.peaks.mz, [20.000000123, 40.000000456])
