"""Unit tests for deterministic MVB-1 candidate preparation helpers."""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from scripts.validation_benchmark import dataset, prepare_mvb1

pytestmark = pytest.mark.core


def _record(
    accession: str,
    laboratory: str,
    instrument: str,
    instrument_type: str,
    inchikey: str,
) -> dataset.Record:
    return dataset.Record(
        accession=accession,
        inchikey=inchikey,
        precursor_mz=200.0,
        mz=np.array([100.0, 120.0, 140.0], dtype=np.float64),
        intensities=np.array([10.0, 20.0, 30.0], dtype=np.float64),
        metadata={
            "accession": accession,
            "laboratory": laboratory,
            "instrument": instrument,
            "instrument_type": instrument_type,
            "name": accession,
            "collision_energy": "20 eV",
            "license": "CC BY",
            "authors": "Synthetic Author",
            "copyright": "Synthetic Copyright",
            "adduct": "[M+H]+",
            "ionization": "ESI",
        },
        source_path=f"{laboratory}/{accession}.txt",
        source_sha256=hashlib.sha256(accession.encode()).hexdigest(),
    )


def test_massbank_metadata_parsers_preserve_missingness_and_units() -> None:
    assert prepare_mvb1.parse_collision_energy("10 eV") == (10.0, "eV", "10 eV")
    assert prepare_mvb1.parse_collision_energy("Ramp 21.1-31.6 eV") == (
        None,
        "eV",
        "Ramp 21.1-31.6 eV",
    )
    assert prepare_mvb1.parse_collision_energy("35 % (nominal)") == (
        35.0,
        "percent",
        "35 % (nominal)",
    )
    assert prepare_mvb1.parse_collision_energy("15 (nominal)") == (
        None,
        "unknown",
        "15 (nominal)",
    )
    assert prepare_mvb1.parse_collision_energy("30 NCE") == (30.0, "NCE", "30 NCE")
    assert prepare_mvb1.parse_retention_time_seconds(
        "AC$CHROMATOGRAPHY: RETENTION_TIME 4.6 min"
    ) == pytest.approx(276.0)
    assert prepare_mvb1.parse_retention_time_seconds(
        "AC$CHROMATOGRAPHY: RETENTION_TIME 90 s"
    ) == pytest.approx(90.0)
    assert prepare_mvb1.parse_retention_time_seconds("no retention tag") is None
    assert prepare_mvb1.classify_inlet("FLOW_INJECTION", "LC-ESI-QTOF") == "FIA"
    assert prepare_mvb1.classify_inlet("direct infusion", "LC-ESI-QTOF") == (
        "direct_infusion"
    )
    assert (
        prepare_mvb1.classify_inlet("AC$CHROMATOGRAPHY: COLUMN_NAME C18", "LC-ESI-QTOF")
        == "LC"
    )
    assert prepare_mvb1.classify_inlet("nothing", "unknown") == "unknown"
    assert (
        prepare_mvb1.classify_analyzer("Bruker maXis Impact", "LC-ESI-QTOF") == "QTOF"
    )
    assert (
        prepare_mvb1.classify_analyzer(
            "LTQ Orbitrap XL Thermo Scientific", "LC-ESI-ITFT"
        )
        == "Orbitrap"
    )
    assert prepare_mvb1._split_authors("A One, B Two") == ["A One", "B Two"]


def test_strict_eligibility_rejects_bare_nominal_collision_energy() -> None:
    record = _record(
        "SYN-1", "LabA", "Bruker maXis", "LC-ESI-QTOF", "AAAAAAAAAAAAAA-BBBBBBBBBB-N"
    )
    record.metadata.update(
        {
            "ms_level": "MS2",
            "polarity": "POSITIVE",
            "ionization": "ESI",
            "adduct": "[M+H]+",
            "confidence": "standard compound",
            "collision_energy": "15 (nominal)",
            "deprecated": False,
        }
    )
    reasons = prepare_mvb1._archive_exclusion_reasons(
        record, "AC$CHROMATOGRAPHY: COLUMN_NAME C18\n"
    )
    assert "ambiguous_collision_energy_unit" in reasons


def test_panel_selection_uses_hash_order_and_instrument_priority() -> None:
    dev_key = "AAAAAAAAAAAAAA-BBBBBBBBBB-N"
    test_key = "CCCCCCCCCCCCCC-DDDDDDDDDD-N"
    records = [
        _record(
            "SYN-A-REF",
            "Eawag",
            "LTQ Orbitrap XL Thermo Scientific",
            "LC-ESI-ITFT",
            dev_key,
        ),
        _record(
            "SYN-A-QUERY",
            "Athens_Univ",
            "Bruker maXis Impact",
            "LC-ESI-QTOF",
            dev_key,
        ),
        _record(
            "SYN-A-SAME-LAB",
            "Athens_Univ",
            "Bruker maXis Impact",
            "LC-ESI-QTOF",
            dev_key,
        ),
        _record(
            "SYN-C-REF",
            "Eawag",
            "LTQ Orbitrap XL Thermo Scientific",
            "LC-ESI-ITFT",
            test_key,
        ),
        _record(
            "SYN-C-QUERY",
            "Athens_Univ",
            "Bruker maXis Impact",
            "LC-ESI-QTOF",
            test_key,
        ),
    ]
    selection = prepare_mvb1.select_candidate_panel(
        records, development_groups=1, test_groups=1
    )
    assert selection["qualifying_connectivity_groups"] == 2
    assert len(selection["selected"]) == 2
    expected_order = sorted(
        ["AAAAAAAAAAAAAA", "CCCCCCCCCCCCCC"],
        key=lambda conn: hashlib.sha256(
            ("massflow-mvb1-v1|" + conn).encode()
        ).hexdigest(),
    )
    assert selection["development_connectivities"] == expected_order[:1]
    assert selection["test_connectivities"] == expected_order[1:2]
    for item in selection["selected"]:
        # QTOF query / Orbitrap reference is preferred over accession order
        # and over a same-lab pair.
        assert item["query"].accession in {"SYN-A-QUERY", "SYN-C-QUERY"}
        assert item["reference"].accession in {"SYN-A-REF", "SYN-C-REF"}
        assert (
            item["query"].metadata["laboratory"]
            != item["reference"].metadata["laboratory"]
        )


def test_record_uid_is_opaque_and_stable() -> None:
    record = _record(
        "MSBNK-Athens_Univ-AU000001",
        "Athens_Univ",
        "Bruker maXis Impact",
        "LC-ESI-QTOF",
        "AAAAAAAAAAAAAA-BBBBBBBBBB-N",
    )
    uid = prepare_mvb1._record_uid(record)
    assert uid == prepare_mvb1._record_uid(copy.deepcopy(record))
    assert "AU000001" not in uid
    assert "AAAAAAAAAAAAAA" not in uid


def test_finalize_refuses_unapproved_owner_decisions(tmp_path: Path) -> None:
    candidate = tmp_path / "candidate"
    candidate.mkdir()
    manifest: dict[str, Any] = {
        "schema_version": 1,
        "status": "draft",
        "dataset_id": "synthetic-draft",
        "protocol_sha256": "1" * 64,
        "identity_policy_sha256": "2" * 64,
        "split_policy_sha256": "3" * 64,
        "harness_commit": "a" * 40,
        "assets": [],
        "record_ledger": None,
        "notes": ["synthetic test only"],
    }
    (candidate / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    (candidate / "candidate-report.json").write_text(
        json.dumps(
            {"unresolved_owner_decisions": [{"decision_id": "structure_labels"}]}
        ),
        encoding="utf-8",
    )
    decisions = tmp_path / "decisions.json"
    decisions.write_text(
        json.dumps(
            {
                "reviewer": "Synthetic Reviewer",
                "review_date_utc": "2026-12-17T00:00:00Z",
                "decisions": [
                    {"decision_id": "structure_labels", "owner_decision": None}
                ],
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="owner-approved"):
        prepare_mvb1.finalize_candidate(
            candidate,
            decisions,
            tmp_path / "frozen",
            expected_candidate_manifest_sha256=dataset.manifest_digest(manifest),
        )
    assert not (tmp_path / "frozen").exists()
