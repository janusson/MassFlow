"""
Charge derivation from a declared adduct in the 5 ppm integrity gate.

Contract under test (``MassFlow.models.SpectrumMetadata``):

* A declared, registry-recognised adduct fully determines the signed charge of
  the ion. A spectrum that declares an adduct but no ``charge`` (the common
  MSP/MGF export shape) must still be mass-verified, because skipping the
  check would admit a precursor that contradicts the spectrum's own formula.
* An adduct outside the registry implies no charge; the mass check stays
  skipped instead of fabricating a verdict.
* The derived charge magnitude is used in the denominator, so a 2+ adduct is
  divided by 2 rather than 1.

All reference masses come from the same ``pyteomics`` monoisotopic values the
production models use, so the fixtures are exact by construction.
"""

from __future__ import annotations

import numpy as np
import pytest
from matchms import Spectrum

from MassFlow.processing import physical_integrity_reason

pytestmark = [pytest.mark.core, pytest.mark.scientific]

CAFFEINE_FORMULA = "C8H10N4O2"
CAFFEINE_MH = 195.087652  # [M+H]+ theoretical m/z of caffeine (monoisotopic)
# Caffeine [M+2H]2+ m/z = (194.080375579 + 2.014552904) / 2
CAFFEINE_M2H = 98.04746424


def _make_spectrum(
    spec_id: str,
    precursor_mz: float,
    *,
    formula: str,
    charge: int | None,
    adduct: str | None,
    ionmode: str | None = None,
) -> Spectrum:
    """Build a spectrum carrying only the metadata the gate reads."""
    metadata: dict[str, object] = {
        "precursor_mz": precursor_mz,
        "id": spec_id,
        "compound_name": spec_id,
        "formula": formula,
    }
    if charge is not None:
        metadata["charge"] = charge
    if adduct is not None:
        metadata["adduct"] = adduct
    if ionmode is not None:
        metadata["ionmode"] = ionmode
    return Spectrum(
        mz=np.array([100.0], dtype=np.float64),
        intensities=np.array([1.0], dtype=np.float64),
        metadata=metadata,
    )


def _precursor_at_ppm(theoretical_mz: float, ppm_error: float) -> float:
    """Precursor m/z deviating from ``theoretical_mz`` by ``ppm_error``."""
    return theoretical_mz * (1.0 + ppm_error / 1e6)


def test_adduct_implies_charge_when_charge_missing() -> None:
    """A 50 ppm deviation must be rejected even though ``charge`` is absent."""
    wrong = _make_spectrum(
        "derived_bad",
        _precursor_at_ppm(CAFFEINE_MH, 50.0),
        formula=CAFFEINE_FORMULA,
        charge=None,
        adduct="[M+H]+",
    )
    reason = physical_integrity_reason(wrong)
    assert reason is not None
    assert "ppm" in reason


def test_consistent_formula_and_adduct_pass_without_charge() -> None:
    """A matching precursor passes on the adduct-implied charge alone."""
    passing = _make_spectrum(
        "derived_ok",
        CAFFEINE_MH,
        formula=CAFFEINE_FORMULA,
        charge=None,
        adduct="[M+H]+",
    )
    assert physical_integrity_reason(passing) is None


def test_adduct_charge_magnitude_is_used() -> None:
    """A 2+ adduct divides the neutral mass by 2, not by 1."""
    as_double_charge = _make_spectrum(
        "derived_2plus",
        CAFFEINE_M2H,
        formula=CAFFEINE_FORMULA,
        charge=None,
        adduct="[M+2H]2+",
    )
    assert physical_integrity_reason(as_double_charge) is None

    as_singly_charged = _make_spectrum(
        "derived_2plus_wrong",
        CAFFEINE_MH,
        formula=CAFFEINE_FORMULA,
        charge=None,
        adduct="[M+2H]2+",
    )
    assert physical_integrity_reason(as_singly_charged) is not None


def test_unknown_adduct_still_skips_the_mass_check() -> None:
    """An adduct outside the registry implies no charge; no verdict is made."""
    unknown = _make_spectrum(
        "derived_unknown",
        999.0,
        formula=CAFFEINE_FORMULA,
        charge=None,
        adduct="[M+Xe]+",
    )
    assert physical_integrity_reason(unknown) is None


def test_explicit_charge_conflict_still_rejected() -> None:
    """An explicit charge contradicting the adduct is rejected, not overwritten."""
    conflicting = _make_spectrum(
        "derived_conflict",
        CAFFEINE_MH,
        formula=CAFFEINE_FORMULA,
        charge=-1,
        adduct="[M+H]+",
        ionmode="positive",
    )
    reason = physical_integrity_reason(conflicting)
    assert reason is not None
