"""Inventory scanner keeps missing metadata missing and gates duplicate claims.

Fixtures are synthetic MassBank-format records built only to exercise parsing and
policy branching; they are not corpus records and carry no chemical findings.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from scripts.validation_benchmark import corpus_inventory
from scripts.validation_benchmark.dataset import _parse

PEAKS = "  50.0000 100 10\n  60.0000 200 20\n  70.0000 300 30\n"


def _record(
    tmp_path: Path,
    *,
    accession: str = "TEST0001",
    ion_mode: str = "POSITIVE",
    adduct: str = "[M+H]+",
    collision_energy: str = "10 eV",
    license_text: str = "CC BY",
    peaks: str = PEAKS,
    inchikey: str = "UHOVQNZJYSORNB-UHFFFAOYSA-N",
) -> tuple[Path, dict]:
    """Write one synthetic record and return its parsed scanner row."""
    text = (
        f"ACCESSION: {accession}\n"
        "RECORD_TITLE: Synthetic standard; LC-ESI-QTOF; MS2\n"
        "DATE: 2026.01.01\n"
        "LICENSE: " + license_text + "\n"
        "AUTHORS: Synthetic Author\n"
        "COMMENT: CONFIDENCE standard compound\n"
        "CH$NAME: Synthetic compound\n"
        "CH$FORMULA: C6H6\n"
        "CH$SMILES: c1ccccc1\n"
        "CH$LINK: INCHIKEY " + inchikey + "\n"
        "AC$INSTRUMENT: Synthetic instrument\n"
        "AC$INSTRUMENT_TYPE: LC-ESI-QTOF\n"
        "AC$MASS_SPECTROMETRY: MS_TYPE MS2\n"
        "AC$MASS_SPECTROMETRY: ION_MODE " + ion_mode + "\n"
        "AC$MASS_SPECTROMETRY: IONIZATION ESI\n"
        "AC$MASS_SPECTROMETRY: COLLISION_ENERGY " + collision_energy + "\n"
        "MS$FOCUSED_ION: PRECURSOR_M/Z 79.0542\n"
        "MS$FOCUSED_ION: PRECURSOR_TYPE " + adduct + "\n"
        "PK$SPLASH: splash10-synthetic0001\n"
        "PK$PEAK: m/z int. rel.int.\n" + peaks + "//\n"
    )
    path = tmp_path / f"{accession}.txt"
    path.write_text(text)
    content = path.read_bytes()
    parsed = _parse(content, f"Test_Lab/{path.name}")
    row = corpus_inventory._row(
        record=parsed,
        fields=corpus_inventory._field_map(content),
        release="synthetic",
        release_commit="0" * 40,
        ordinal=0,
    )
    return path, row


def test_eligible_record_keeps_declared_values(tmp_path: Path) -> None:
    _, row = _record(tmp_path)
    assert row["selection"]["disposition"] == "eligible"
    assert row["measurement"]["charge"] == 1
    assert row["measurement"]["precursor_mz"] == pytest.approx(79.0542)
    assert row["measurement"]["collision_energy_value"] == 10.0
    assert row["measurement"]["collision_energy_unit"] == "eV"
    assert row["rights"]["redistribute"] == "allowed"
    assert row["chemical_identity"]["truth_tier"] == "repository_asserted"
    assert row["chemical_identity"]["connectivity_key"] == "UHOVQNZJYSORNB"


def test_unitless_collision_energy_stays_unknown(tmp_path: Path) -> None:
    _, row = _record(tmp_path, collision_energy="15 (nominal)")
    measurement = row["measurement"]
    assert measurement["collision_energy_value"] is None
    assert measurement["collision_energy_unit"] == "unknown"
    assert measurement["collision_energy_original"] == "15 (nominal)"
    assert "collision_energy_unit_missing" in row["selection"]["reasons"]


def test_polarity_charge_conflict_is_excluded(tmp_path: Path) -> None:
    _, row = _record(tmp_path, ion_mode="NEGATIVE", adduct="[M+H]+")
    assert row["selection"]["disposition"] == "excluded"
    assert "polarity_charge_conflict" in row["selection"]["reasons"]


def test_too_few_peaks_is_excluded(tmp_path: Path) -> None:
    _, row = _record(tmp_path, peaks="  50.0000 100 10\n  60.0000 200 20\n")
    assert row["selection"]["disposition"] == "excluded"
    assert "too_few_peaks_for_min_matched_peaks" in row["selection"]["reasons"]


def test_uncleared_licence_is_challenged_not_eligible(tmp_path: Path) -> None:
    _, row = _record(tmp_path, license_text="CC BY-SA")
    assert row["selection"]["disposition"] == "challenge"
    assert row["rights"]["redistribute"] == "restricted"
    assert "license_not_cleared" in row["selection"]["reasons"]


def test_low_information_hash_collision_is_not_a_duplicate(tmp_path: Path) -> None:
    _, first = _record(tmp_path, accession="TEST0001", peaks="  50.0000 100 10\n")
    _, second = _record(
        tmp_path,
        accession="TEST0002",
        peaks="  50.0000 100 10\n",
        inchikey="UHOVQNZJYSORNE-UHFFFAOYSA-N",
    )
    assert (
        first["spectral_content"]["raw_peak_sha256"]
        == (second["spectral_content"]["raw_peak_sha256"])
    )
    exact, _, collisions = corpus_inventory._duplicates([first, second])
    assert exact == []
    assert len(collisions) == 1
    assert collisions[0]["decision"] == "not_duplicate_evidence"
