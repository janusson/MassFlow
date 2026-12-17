"""Offline known-answer qualification for MVB-1 validation and accounting.

Every dataset and candidate ledger in this module is synthetic software-test
evidence. It is not measured scientific data, identification accuracy or FDR
validation.
"""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from matchms import Spectrum

pytestmark = pytest.mark.core

SYNTHETIC_MZ = np.array([100.0, 120.0, 140.0, 160.0], dtype=np.float64)
SYNTHETIC_INTENSITIES = np.array([10.0, 20.0, 30.0, 40.0], dtype=np.float64)
SYNTHETIC_PEAK_HASH = hashlib.sha256(
    SYNTHETIC_MZ.astype("<f8").tobytes() + SYNTHETIC_INTENSITIES.astype("<f8").tobytes()
).hexdigest()
DEV_FULL = "DEVAAAAAAAAAAA-BBBBBBBBBB-N"
DEV_CONNECTIVITY = "DEVAAAAAAAAAAA"
TEST_FULL = "TSTAAAAAAAAAAA-CCCCCCCCCC-N"
TEST_CONNECTIVITY = "TSTAAAAAAAAAAA"
BACKGROUND_FULL = "BGDAAAAAAAAAAA-EEEEEEEEEE-N"
BACKGROUND_CONNECTIVITY = "BGDAAAAAAAAAAA"
CHALLENGE_FULL = "CHLAAAAAAAAAAA-FFFFFFFFFF-N"
EXCLUDED_FULL = "EXCAAAAAAAAAAA-GGGGGGGGGG-N"


def _api() -> Any:
    from scripts.validation_benchmark import dataset_validation

    return dataset_validation


def _write_jsonl(path: Path, rows: list[dict[str, Any]]) -> None:
    path.write_text(
        "".join(
            json.dumps(row, sort_keys=True, allow_nan=False) + "\n" for row in rows
        ),
        encoding="utf-8",
    )


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _record(
    uid: str,
    *,
    accession: str,
    ordinal: int,
    full_key: str,
    disposition: str,
    split: str,
    roles: list[str],
    acquisition_group: str | None,
    duplicate_component: str,
    independence: str,
    evidence: list[str],
    rights_redistribute: str = "allowed",
    truth_tier: str = "verified_standard",
    reasons: list[str] | None = None,
) -> dict[str, Any]:
    raw_hash = (
        hashlib.sha256(f"raw:{uid}".encode()).hexdigest()
        if acquisition_group is not None
        else None
    )
    return {
        "record_uid": uid,
        "source": {
            "namespace": "synthetic-namespace",
            "accession": accession,
            "asset_id": "source-1",
            "parser_ordinal": ordinal,
            "native_scan": None,
            "annotation_revision": None,
        },
        "chemical_identity": {
            "structure_key": full_key if full_key else uid,
            "original_inchikey": full_key or None,
            "standardized_inchikey": full_key or None,
            "connectivity_key": (full_key.split("-")[0] if full_key else None),
            "standardization_policy_id": "synthetic-standardization-v1",
            "truth_tier": truth_tier,
            "truth_evidence": (
                ["https://example.invalid/synthetic-evidence"]
                if truth_tier == "verified_standard"
                else []
            ),
        },
        "measurement": {
            "spectrum_kind": "experimental_ms2",
            "ms_level": 2,
            "precursor_mz": 100.0,
            "adduct": "[M+H]+",
            "charge": 1,
            "polarity": "positive",
            "instrument_model": "SYNTHETIC-QTOF",
            "analyzer": "QTOF",
            "collision_energy_value": 20.0,
            "collision_energy_unit": "eV",
            "collision_energy_original": "20 eV",
            "retention_time_seconds": 60.0,
            "spectrum_representation": "centroid",
            "ionization_method": "ESI",
            "ionization_method_original": "ESI",
            "inlet_type": "FIA",
        },
        "lineage": {
            "acquisition_group_id": acquisition_group,
            "raw_file_sha256": raw_hash,
            "laboratory": "Synthetic Lab A" if acquisition_group else None,
            "sample_or_standard_lot_id": (f"lot-{uid}" if acquisition_group else None),
            "derivative_parent_uids": [],
            "duplicate_component_id": duplicate_component,
            "independence": independence,
            "independence_evidence": evidence,
        },
        "rights": {
            "license_id": "CC-BY-4.0",
            "attribution": "Synthetic software-fixture author",
            "evidence_urls": ["https://example.invalid/license"],
            "redistribute": rights_redistribute,
        },
        "spectral_content": {
            "raw_peak_sha256": SYNTHETIC_PEAK_HASH,
            "normalized_peak_sha256": None,
            "peak_count": 4,
            "hash_policy_id": "sorted-float64-mz-intensity-le-v1",
        },
        "selection": {
            "disposition": disposition,
            "reasons": reasons or [],
            "split": split,
            "roles": roles,
        },
    }


def _base_records() -> list[dict[str, Any]]:
    return [
        _record(
            "q-dev",
            accession="SYN-Q-DEV",
            ordinal=0,
            full_key=DEV_FULL,
            disposition="eligible",
            split="development",
            roles=["query"],
            acquisition_group="acq-q-dev",
            duplicate_component="dup-q-dev",
            independence="unknown",
            evidence=["synthetic query acquisition record"],
        ),
        _record(
            "r-dev",
            accession="SYN-R-DEV",
            ordinal=1,
            full_key=DEV_FULL,
            disposition="eligible",
            split="reference_only",
            roles=["reference"],
            acquisition_group="acq-r-dev",
            duplicate_component="dup-r-dev",
            independence="verified",
            evidence=["synthetic independent acquisition"],
        ),
        _record(
            "q-test",
            accession="SYN-Q-TEST",
            ordinal=2,
            full_key=TEST_FULL,
            disposition="eligible",
            split="test",
            roles=["query"],
            acquisition_group="acq-q-test",
            duplicate_component="dup-q-test",
            independence="unknown",
            evidence=["synthetic query acquisition record"],
        ),
        _record(
            "r-test",
            accession="SYN-R-TEST",
            ordinal=3,
            full_key=TEST_FULL,
            disposition="eligible",
            split="reference_only",
            roles=["reference"],
            acquisition_group="acq-r-test",
            duplicate_component="dup-r-test",
            independence="verified",
            evidence=["synthetic independent acquisition"],
        ),
        _record(
            "r-bg",
            accession="SYN-R-BG",
            ordinal=4,
            full_key=BACKGROUND_FULL,
            disposition="eligible",
            split="reference_only",
            roles=["reference"],
            acquisition_group="acq-r-bg",
            duplicate_component="dup-r-bg",
            independence="verified",
            evidence=["synthetic independent acquisition"],
        ),
        _record(
            "x-challenge",
            accession="SYN-X-CHALLENGE",
            ordinal=5,
            full_key=CHALLENGE_FULL,
            disposition="challenge",
            split="excluded",
            roles=[],
            acquisition_group=None,
            duplicate_component="dup-x-challenge",
            independence="unknown",
            evidence=[],
            truth_tier="unknown",
            reasons=["synthetic challenge metadata defect"],
        ),
        _record(
            "x-excluded",
            accession="SYN-X-EXCLUDED",
            ordinal=6,
            full_key=EXCLUDED_FULL,
            disposition="excluded",
            split="excluded",
            roles=[],
            acquisition_group=None,
            duplicate_component="dup-x-excluded",
            independence="unknown",
            evidence=[],
            truth_tier="unknown",
            reasons=["synthetic out-of-scope record"],
        ),
    ]


def _sidecars(records: list[dict[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    structures = []
    for record in records:
        identity = record["chemical_identity"]
        primary = record["selection"]["disposition"] == "eligible"
        adjudication: dict[str, Any] = (
            {
                "status": "adjudicated",
                "adjudicator": "synthetic-reviewer",
                "method": "synthetic-adjudication-v1",
                "evidence": ["https://example.invalid/synthetic-review"],
            }
            if primary
            else {
                "status": "unresolved",
                "adjudicator": None,
                "method": "synthetic-adjudication-v1",
                "evidence": [],
            }
        )
        structures.append(
            {
                "record_uid": record["record_uid"],
                **copy.deepcopy(identity),
                "adjudication": adjudication,
            }
        )
    acquisition_rows = []
    for record in records:
        lineage = record["lineage"]
        group = lineage["acquisition_group_id"]
        if group is None:
            continue
        acquisition_rows.append(
            {
                "acquisition_group_id": group,
                "record_uids": [record["record_uid"]],
                "raw_file_sha256": lineage["raw_file_sha256"],
                "laboratory": lineage["laboratory"],
                "instrument_model": "SYNTHETIC-QTOF",
                "method": "synthetic FIA method",
                "independence_evidence": lineage["independence_evidence"],
            }
        )
    duplicate_rows = []
    for record in records:
        component = record["lineage"]["duplicate_component_id"]
        decision = (
            "excluded"
            if record["selection"]["disposition"] == "excluded"
            else "retained"
        )
        duplicate_rows.append(
            {
                "duplicate_component_id": component,
                "record_uids": [record["record_uid"]],
                "rule_id": "synthetic-rule-v1",
                "rule_version": "1.0",
                "evidence": ["synthetic duplicate screening record"],
                "decision": decision,
                "adjudication": {
                    "status": "adjudicated",
                    "adjudicator": "synthetic-reviewer",
                    "evidence": ["https://example.invalid/synthetic-duplicate-review"],
                },
            }
        )
    membership = {
        "r-dev": ["L0", "L50"],
        "r-test": ["L0"],
        "r-bg": ["L0", "L50"],
    }
    selection_rows: list[dict[str, Any]] = [
        {
            "kind": "inventory",
            "counts": {
                "imported": 7,
                "eligible": 5,
                "excluded": 1,
                "challenge": 1,
                "queries_selected": 2,
            },
            "recorded_at": "2026-12-17T00:00:00Z",
        }
    ]
    for rank, record in enumerate(records):
        uid = record["record_uid"]
        selection = record["selection"]
        selection_rows.append(
            {
                "kind": "record",
                "record_uid": uid,
                "selection_rank": rank,
                "split": selection["split"],
                "included_in_libraries": membership.get(uid, []),
                "exclusion_reason": (
                    selection["reasons"][0]
                    if selection["disposition"] in {"excluded", "challenge"}
                    else None
                ),
                "recorded_at": "2026-12-17T00:00:00Z",
            }
        )
    license_rows = [
        {
            "record_uid": record["record_uid"],
            "license_id": record["rights"]["license_id"],
            "license_text_locator": "https://example.invalid/license-text",
            "authors": ["Synthetic Author"],
            "attribution": record["rights"]["attribution"],
            "evidence_urls": record["rights"]["evidence_urls"],
            "access": "available",
            "redistribute": record["rights"]["redistribute"],
        }
        for record in records
    ]
    label_rows = [
        {
            "query_uid": "q-dev",
            "full_inchikey": DEV_FULL,
            "connectivity_key": DEV_CONNECTIVITY,
            "truth_present_by_library": {"L0": True, "L50": True},
            "independent_reference_record_uids": ["r-dev"],
            "adjudication": {
                "status": "adjudicated",
                "adjudicator": "synthetic-evaluator",
                "method": "synthetic-label-review-v1",
                "evidence": ["https://example.invalid/synthetic-label-review"],
            },
        },
        {
            "query_uid": "q-test",
            "full_inchikey": TEST_FULL,
            "connectivity_key": TEST_CONNECTIVITY,
            "truth_present_by_library": {"L0": True, "L50": False},
            "independent_reference_record_uids": ["r-test"],
            "adjudication": {
                "status": "adjudicated",
                "adjudicator": "synthetic-evaluator",
                "method": "synthetic-label-review-v1",
                "evidence": ["https://example.invalid/synthetic-label-review"],
            },
        },
    ]
    return {
        "structures": structures,
        "acquisitions": acquisition_rows,
        "duplicates": duplicate_rows,
        "selection": selection_rows,
        "licenses": license_rows,
        "labels": label_rows,
    }


def _asset(
    kind: str, filename: str, root: Path, asset_id: str | None = None
) -> dict[str, Any]:
    path = root / filename
    return {
        "asset_id": asset_id or f"asset-{kind}-{Path(filename).stem}",
        "kind": kind,
        "url": f"https://example.invalid/{filename}",
        "version": "synthetic-v1",
        "sha256": _sha256(path),
        "bytes": path.stat().st_size,
        "local_path": filename,
        "license_evidence_url": "https://example.invalid/license",
        "redistribution": "allowed",
    }


def _write_manifest(
    root: Path, *, record_count: int | None = None, status: str = "frozen"
) -> None:
    source = root / "source.txt"
    assets = [_asset("source", "source.txt", root, "source-1")]
    for kind, filename in (
        ("structures", "structures.jsonl"),
        ("acquisitions", "acquisitions.jsonl"),
        ("duplicates", "duplicates.jsonl"),
        ("selection", "selection.jsonl"),
        ("licenses", "licenses.jsonl"),
        ("labels", "labels.private.jsonl"),
    ):
        assets.append(_asset(kind, filename, root))
    for filename in ("queries.mgf", "library-L0.msp", "library-L50.msp"):
        assets.append(_asset("derivative", filename, root))
    ledger_path = root / "records.jsonl"
    ledger_lines = ledger_path.read_text(encoding="utf-8").splitlines()
    manifest = {
        "schema_version": 1,
        "status": status,
        "dataset_id": "synthetic-mvb1-software-fixture",
        "protocol_sha256": "1" * 64,
        "identity_policy_sha256": "2" * 64,
        "split_policy_sha256": "3" * 64,
        "harness_commit": "a" * 40,
        "assets": assets,
        "record_ledger": {
            "path": "records.jsonl",
            "sha256": _sha256(ledger_path),
            "record_count": (
                len(ledger_lines) if record_count is None else record_count
            ),
        },
        "notes": [
            "Synthetic software-test fixture only; not measured scientific validation.",
            f"Source placeholder bytes: {source.stat().st_size}.",
        ],
    }
    # Remove the f-string placeholder from notes deterministically.
    manifest["notes"] = [
        "Synthetic software-test fixture only; not measured scientific validation."
    ]
    (root / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def _search_spectrum(record: dict[str, Any], *, query: bool) -> Spectrum:
    metadata: dict[str, Any] = {
        "id": record["record_uid"],
        "precursor_mz": 100.0,
        "adduct": "[M+H]+",
        "charge": 1,
        "ionmode": "positive",
        "instrument": "SYNTHETIC-QTOF",
        "collision_energy": "20 eV",
    }
    if query:
        metadata["compound_name"] = record["record_uid"]
    else:
        metadata["compound_name"] = f"Synthetic {record['record_uid']}"
        metadata["source_accession"] = record["source"]["accession"]
        metadata["inchikey"] = record["chemical_identity"]["standardized_inchikey"]
    return Spectrum(
        SYNTHETIC_MZ.copy(),
        SYNTHETIC_INTENSITIES.copy(),
        metadata=metadata,
        metadata_harmonization=False,
    )


def _write_search_inputs(root: Path, records: list[dict[str, Any]]) -> None:
    from MassFlow import io

    by_uid = {record["record_uid"]: record for record in records}
    query_ids = ["q-dev", "q-test"]
    l0_ids = ["r-dev", "r-test", "r-bg"]
    l50_ids = ["r-dev", "r-bg"]
    io.save_spectra_to_mgf(
        [_search_spectrum(by_uid[uid], query=True) for uid in query_ids],
        root / "queries.mgf",
    )
    io.save_spectra_to_msp(
        [_search_spectrum(by_uid[uid], query=False) for uid in l0_ids],
        root / "library-L0.msp",
    )
    io.save_spectra_to_msp(
        [_search_spectrum(by_uid[uid], query=False) for uid in l50_ids],
        root / "library-L50.msp",
    )


def _build_dataset(root: Path) -> Path:
    root.mkdir(parents=True)
    (root / "source.txt").write_text(
        "synthetic source bytes only; no experimental spectra\n", encoding="utf-8"
    )
    records = _base_records()
    _write_jsonl(root / "records.jsonl", records)
    sidecars = _sidecars(records)
    _write_jsonl(root / "structures.jsonl", sidecars["structures"])
    _write_jsonl(root / "acquisitions.jsonl", sidecars["acquisitions"])
    _write_jsonl(root / "duplicates.jsonl", sidecars["duplicates"])
    _write_jsonl(root / "selection.jsonl", sidecars["selection"])
    _write_jsonl(root / "licenses.jsonl", sidecars["licenses"])
    _write_jsonl(root / "labels.private.jsonl", sidecars["labels"])
    _write_search_inputs(root, records)
    _write_manifest(root)
    return root


def _read_jsonl(path: Path) -> list[dict[str, Any]]:
    return [
        json.loads(line)
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


def _refresh_manifest(root: Path) -> None:
    manifest_path = root / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for asset in manifest["assets"]:
        path = root / asset["local_path"]
        asset["sha256"] = _sha256(path)
        asset["bytes"] = path.stat().st_size
    ledger_path = root / manifest["record_ledger"]["path"]
    manifest["record_ledger"]["sha256"] = _sha256(ledger_path)
    manifest["record_ledger"]["record_count"] = len(
        ledger_path.read_text(encoding="utf-8").splitlines()
    )
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def _codes(report: dict[str, Any]) -> set[str]:
    return {issue["code"] for issue in report["errors"]}


def test_valid_synthetic_manifest_passes_semantic_validation(tmp_path: Path) -> None:
    validation = _api()
    root = _build_dataset(tmp_path / "dataset")
    report = validation.validate_dataset(root)
    assert report["valid"], report["errors"]
    assert report["counts"] == {
        "records": 7,
        "eligible": 5,
        "excluded": 1,
        "challenge": 1,
        "queries": 2,
        "reference_records": 3,
        "labels": 2,
        "search_queries": 2,
        "search_library_L0": 3,
        "search_library_L50": 2,
    }
    assert len(report["manifest_sha256"]) == 64
    validation.require_valid_dataset(
        root, expected_manifest_sha256=report["manifest_sha256"]
    )


@pytest.mark.parametrize("change", ["modified", "missing", "wrong_bytes"])
def test_source_asset_integrity_is_verified(tmp_path: Path, change: str) -> None:
    validation = _api()
    root = _build_dataset(tmp_path / "dataset")
    source = root / "source.txt"
    if change == "modified":
        source.write_text("tampered source bytes\n", encoding="utf-8")
        expected = "asset_sha256_mismatch"
    elif change == "missing":
        source.unlink()
        expected = "asset_missing"
    else:
        manifest_path = root / "manifest.json"
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        manifest["assets"][0]["bytes"] = 1
        manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
        expected = "asset_byte_length_mismatch"
    report = validation.validate_dataset(root)
    assert not report["valid"]
    assert expected in _codes(report)
    with pytest.raises(validation.DatasetValidationError):
        validation.require_valid_dataset(root)


def test_frozen_search_inputs_enforce_membership_blinding_and_peak_hashes(
    tmp_path: Path,
) -> None:
    validation = _api()
    root = _build_dataset(tmp_path / "extra-library")
    from MassFlow import io

    records = {row["record_uid"]: row for row in _read_jsonl(root / "records.jsonl")}
    (root / "library-L50.msp").unlink()
    io.save_spectra_to_msp(
        [
            _search_spectrum(records["r-dev"], query=False),
            _search_spectrum(records["r-test"], query=False),
            _search_spectrum(records["r-bg"], query=False),
        ],
        root / "library-L50.msp",
    )
    _refresh_manifest(root)
    codes = _codes(validation.validate_dataset(root))
    assert "unexpected_library_search_record" in codes

    root_query = _build_dataset(tmp_path / "query-leak")
    metadata_leak = _search_spectrum(records["q-dev"], query=True)
    metadata_leak.set("inchikey", DEV_FULL)
    (root_query / "queries.mgf").unlink()
    io.save_spectra_to_mgf(
        [metadata_leak, _search_spectrum(records["q-test"], query=True)],
        root_query / "queries.mgf",
    )
    _refresh_manifest(root_query)
    assert "query_search_answer_leakage" in _codes(
        validation.validate_dataset(root_query)
    )

    root_peak = _build_dataset(tmp_path / "peak-mismatch")
    changed = _search_spectrum(records["r-dev"], query=False)
    changed = Spectrum(
        changed.peaks.mz.copy(),
        changed.peaks.intensities * 2,
        metadata=dict(changed.metadata),
        metadata_harmonization=False,
    )
    (root_peak / "library-L0.msp").unlink()
    io.save_spectra_to_msp(
        [
            changed,
            _search_spectrum(records["r-test"], query=False),
            _search_spectrum(records["r-bg"], query=False),
        ],
        root_peak / "library-L0.msp",
    )
    _refresh_manifest(root_peak)
    assert "search_input_peak_hash_mismatch" in _codes(
        validation.validate_dataset(root_peak)
    )

    root_missing = _build_dataset(tmp_path / "missing-search")
    (root_missing / "library-L50.msp").unlink()
    manifest = json.loads((root_missing / "manifest.json").read_text())
    manifest["assets"] = [
        asset
        for asset in manifest["assets"]
        if asset["local_path"] != "library-L50.msp"
    ]
    (root_missing / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    _refresh_manifest(root_missing)
    assert "missing_search_input" in _codes(validation.validate_dataset(root_missing))


def test_duplicate_uid_and_unresolved_reference_are_rejected(tmp_path: Path) -> None:
    validation = _api()
    root = _build_dataset(tmp_path / "dataset")
    records = _read_jsonl(root / "records.jsonl")
    records.append(copy.deepcopy(records[0]))
    _write_jsonl(root / "records.jsonl", records)
    _refresh_manifest(root)
    assert "duplicate_record_uid" in _codes(validation.validate_dataset(root))

    root2 = _build_dataset(tmp_path / "dataset2")
    records = _read_jsonl(root2 / "records.jsonl")
    records[3]["lineage"]["derivative_parent_uids"] = ["no-such-record"]
    _write_jsonl(root2 / "records.jsonl", records)
    _refresh_manifest(root2)
    report = validation.validate_dataset(root2)
    assert "unresolved_derivative_parent" in _codes(report)


def test_inventory_and_population_counts_must_reconcile(tmp_path: Path) -> None:
    validation = _api()
    root = _build_dataset(tmp_path / "dataset")
    selection = _read_jsonl(root / "selection.jsonl")
    selection[0]["counts"]["eligible"] = 6
    _write_jsonl(root / "selection.jsonl", selection)
    _refresh_manifest(root)
    report = validation.validate_dataset(root)
    assert "inventory_count_mismatch" in _codes(report)
    assert "inventory_partition_mismatch" in _codes(report)


def test_development_test_structure_and_acquisition_leakage_is_rejected(
    tmp_path: Path,
) -> None:
    validation = _api()
    root = _build_dataset(tmp_path / "structure-leak")
    records = _read_jsonl(root / "records.jsonl")
    test_query = next(row for row in records if row["record_uid"] == "q-test")
    test_query["chemical_identity"]["structure_key"] = DEV_FULL
    test_query["chemical_identity"]["original_inchikey"] = DEV_FULL
    test_query["chemical_identity"]["standardized_inchikey"] = DEV_FULL
    test_query["chemical_identity"]["connectivity_key"] = DEV_CONNECTIVITY
    test_query["chemical_identity"]["truth_evidence"] = [
        "https://example.invalid/synthetic-evidence"
    ]
    _write_jsonl(root / "records.jsonl", records)
    structures = _read_jsonl(root / "structures.jsonl")
    structure = next(row for row in structures if row["record_uid"] == "q-test")
    for field in (
        "structure_key",
        "original_inchikey",
        "standardized_inchikey",
        "connectivity_key",
    ):
        structure[field] = test_query["chemical_identity"][field]
    _write_jsonl(root / "structures.jsonl", structures)
    labels = _read_jsonl(root / "labels.private.jsonl")
    label = next(row for row in labels if row["query_uid"] == "q-test")
    label["full_inchikey"] = DEV_FULL
    label["connectivity_key"] = DEV_CONNECTIVITY
    _write_jsonl(root / "labels.private.jsonl", labels)
    _refresh_manifest(root)
    codes = _codes(validation.validate_dataset(root))
    assert "development_test_structure_leakage" in codes
    assert "development_test_connectivity_leakage" in codes

    root2 = _build_dataset(tmp_path / "acquisition-leak")
    records = _read_jsonl(root2 / "records.jsonl")
    for uid in ("q-dev", "q-test"):
        record = next(row for row in records if row["record_uid"] == uid)
        record["lineage"]["acquisition_group_id"] = "acq-shared"
        record["lineage"]["raw_file_sha256"] = hashlib.sha256(
            b"shared synthetic raw"
        ).hexdigest()
    _write_jsonl(root2 / "records.jsonl", records)
    acquisitions = _read_jsonl(root2 / "acquisitions.jsonl")
    acquisitions = [
        row
        for row in acquisitions
        if row["acquisition_group_id"] not in {"acq-q-dev", "acq-q-test"}
    ]
    acquisitions.append(
        {
            "acquisition_group_id": "acq-shared",
            "record_uids": ["q-dev", "q-test"],
            "raw_file_sha256": hashlib.sha256(b"shared synthetic raw").hexdigest(),
            "laboratory": "Synthetic Lab A",
            "instrument_model": "SYNTHETIC-QTOF",
            "method": "synthetic FIA method",
            "independence_evidence": ["synthetic shared acquisition"],
        }
    )
    _write_jsonl(root2 / "acquisitions.jsonl", acquisitions)
    _refresh_manifest(root2)
    codes2 = _codes(validation.validate_dataset(root2))
    assert "development_test_acquisition_leakage" in codes2


def test_query_reference_duplicate_component_leakage_is_rejected(
    tmp_path: Path,
) -> None:
    validation = _api()
    root = _build_dataset(tmp_path / "dataset")
    records = _read_jsonl(root / "records.jsonl")
    reference = next(row for row in records if row["record_uid"] == "r-test")
    reference["lineage"]["duplicate_component_id"] = "dup-q-test"
    _write_jsonl(root / "records.jsonl", records)
    duplicates = _read_jsonl(root / "duplicates.jsonl")
    duplicates = [
        row for row in duplicates if row["duplicate_component_id"] != "dup-r-test"
    ]
    component = next(
        row for row in duplicates if row["duplicate_component_id"] == "dup-q-test"
    )
    component["record_uids"] = ["q-test", "r-test"]
    _write_jsonl(root / "duplicates.jsonl", duplicates)
    _refresh_manifest(root)
    codes = _codes(validation.validate_dataset(root))
    assert "query_reference_duplicate_leakage" in codes


@pytest.mark.parametrize(
    ("mutation", "expected"),
    [
        ("absent_leak", "truth_absent_connectivity_leakage"),
        ("present_removed", "truth_present_missing_reference"),
        ("non_independent_ref", "non_independent_truth_reference"),
    ],
)
def test_truth_removal_and_independence_assignments_are_verified(
    tmp_path: Path, mutation: str, expected: str
) -> None:
    validation = _api()
    root = _build_dataset(tmp_path / f"dataset-{mutation}")
    if mutation == "absent_leak":
        selection = _read_jsonl(root / "selection.jsonl")
        row = next(row for row in selection if row.get("record_uid") == "r-test")
        row["included_in_libraries"] = ["L0", "L50"]
        _write_jsonl(root / "selection.jsonl", selection)
    elif mutation == "present_removed":
        selection = _read_jsonl(root / "selection.jsonl")
        row = next(row for row in selection if row.get("record_uid") == "r-dev")
        row["included_in_libraries"] = ["L0"]
        _write_jsonl(root / "selection.jsonl", selection)
    else:
        records = _read_jsonl(root / "records.jsonl")
        reference = next(row for row in records if row["record_uid"] == "r-test")
        reference["lineage"]["acquisition_group_id"] = "acq-q-test"
        _write_jsonl(root / "records.jsonl", records)
        acquisitions = _read_jsonl(root / "acquisitions.jsonl")
        row = next(
            row for row in acquisitions if row["acquisition_group_id"] == "acq-q-test"
        )
        row["record_uids"] = ["q-test", "r-test"]
        acquisitions = [
            row for row in acquisitions if row["acquisition_group_id"] != "acq-r-test"
        ]
        _write_jsonl(root / "acquisitions.jsonl", acquisitions)
    _refresh_manifest(root)
    assert expected in _codes(validation.validate_dataset(root))


def test_rights_and_adjudication_must_be_explicit_and_valid(tmp_path: Path) -> None:
    validation = _api()
    root = _build_dataset(tmp_path / "rights")
    records = _read_jsonl(root / "records.jsonl")
    records[0]["rights"]["redistribute"] = "unresolved"
    _write_jsonl(root / "records.jsonl", records)
    licenses = _read_jsonl(root / "licenses.jsonl")
    licenses[0]["redistribute"] = "unresolved"
    _write_jsonl(root / "licenses.jsonl", licenses)
    _refresh_manifest(root)
    assert "unresolved_or_restricted_rights" in _codes(
        validation.validate_dataset(root)
    )

    root_missing = _build_dataset(tmp_path / "missing-rights")
    records = _read_jsonl(root_missing / "records.jsonl")
    del records[0]["rights"]
    _write_jsonl(root_missing / "records.jsonl", records)
    _refresh_manifest(root_missing)
    assert "record_schema_invalid" in _codes(validation.validate_dataset(root_missing))

    root2 = _build_dataset(tmp_path / "adjudication")
    structures = _read_jsonl(root2 / "structures.jsonl")
    structure = next(row for row in structures if row["record_uid"] == "q-test")
    structure["adjudication"]["status"] = "unresolved"
    structure["adjudication"]["adjudicator"] = None
    structure["adjudication"]["evidence"] = []
    _write_jsonl(root2 / "structures.jsonl", structures)
    labels = _read_jsonl(root2 / "labels.private.jsonl")
    label = next(row for row in labels if row["query_uid"] == "q-test")
    label["adjudication"]["status"] = "unresolved"
    label["adjudication"]["adjudicator"] = None
    label["adjudication"]["evidence"] = []
    _write_jsonl(root2 / "labels.private.jsonl", labels)
    _refresh_manifest(root2)
    codes = _codes(validation.validate_dataset(root2))
    assert "unresolved_adjudication" in codes
    assert "unresolved_label_adjudication" in codes
    # A full InChIKey and populated metadata cannot satisfy adjudication.
    assert structure["standardized_inchikey"] == TEST_FULL


def test_empty_or_incomplete_draft_cannot_promote_to_frozen(tmp_path: Path) -> None:
    validation = _api()
    root = tmp_path / "empty-draft"
    root.mkdir()
    template = (
        Path(__file__).resolve().parents[1]
        / "docs/validation/program/manifest.template.json"
    )
    (root / "manifest.json").write_text(template.read_text(), encoding="utf-8")
    report = validation.validate_dataset(root)
    assert not report["valid"]
    assert "manifest_not_frozen" in _codes(report)
    assert "missing_record_ledger" in _codes(report)
    assert "missing_manifest_asset" in _codes(report)

    manifest = json.loads((root / "manifest.json").read_text())
    manifest["status"] = "frozen"
    (root / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    frozen_report = validation.validate_dataset(root)
    assert not frozen_report["valid"]
    assert "manifest_schema_invalid" in _codes(frozen_report)


def test_manifest_digest_pin_is_checked(tmp_path: Path) -> None:
    validation = _api()
    root = _build_dataset(tmp_path / "dataset")
    report = validation.validate_dataset(root, expected_manifest_sha256="0" * 64)
    assert "manifest_sha256_mismatch" in _codes(report)


def _known_answer_queries() -> list[dict[str, Any]]:
    return [
        {
            "query_id": "q1",
            "inchikey": "AAAAAAAAAAAAAA-BBBBBBBBBB-N",
            "connectivity": "AAAAAAAAAAAAAA",
            "eligible": True,
            "present": True,
            "state": "scored",
            "stratum": "s1",
        },
        {
            "query_id": "q2",
            "inchikey": "BBBBBBBBBBBBBB-BBBBBBBBBB-N",
            "connectivity": "BBBBBBBBBBBBBB",
            "eligible": True,
            "present": True,
            "state": "scored",
            "stratum": "s1",
        },
        {
            "query_id": "q3",
            "inchikey": "CCCCCCCCCCCCCC-BBBBBBBBBB-N",
            "connectivity": "CCCCCCCCCCCCCC",
            "eligible": True,
            "present": True,
            "state": "processing_rejected",
            "reasons": ["minimum_peak_count"],
            "stratum": "s1",
        },
        {
            "query_id": "q4",
            "inchikey": "DDDDDDDDDDDDDD-BBBBBBBBBB-N",
            "connectivity": "DDDDDDDDDDDDDD",
            "eligible": True,
            "present": False,
            "state": "scored",
            "stratum": "s2",
        },
        {
            "query_id": "q5",
            "inchikey": "EEEEEEEEEEEEEE-BBBBBBBBBB-N",
            "connectivity": "EEEEEEEEEEEEEE",
            "eligible": True,
            "present": False,
            "state": "scored",
            "stratum": "s2",
        },
        {
            "query_id": "q6",
            "inchikey": "ZZZZZZZZZZZZZZ-BBBBBBBBBB-N",
            "connectivity": "ZZZZZZZZZZZZZZ",
            "eligible": True,
            "present": True,
            "state": "scored",
            "stratum": "s1",
        },
        {
            "query_id": "q7",
            "inchikey": "FFFFFFFFFFFFFF-BBBBBBBBBB-N",
            "connectivity": "FFFFFFFFFFFFFF",
            "eligible": False,
            "present": False,
            "state": "scored",
            "stratum": "s2",
        },
        {
            "query_id": "q8",
            "inchikey": "QQQQQQQQQQQQQQ-AAAAAAAAAA-N",
            "connectivity": "QQQQQQQQQQQQQQ",
            "eligible": True,
            "present": True,
            "state": "scored",
            "stratum": "s1",
        },
    ]


def _known_answer_rows() -> list[dict[str, Any]]:
    return [
        {
            "query_id": "q1",
            "reference_id": "r1a",
            "inchikey": "AAAAAAAAAAAAAA-BBBBBBBBBB-N",
            "score": 0.90,
            "is_decoy": False,
        },
        {
            "query_id": "q1",
            "reference_id": "r1b",
            "inchikey": "AAAAAAAAAAAAAA-BBBBBBBBBB-N",
            "score": 0.88,
            "is_decoy": False,
        },
        {
            "query_id": "q1",
            "reference_id": "decoy-1",
            "inchikey": "DDDDDDDDDDDDDD-CCCCCCCCCC-N",
            "score": 0.99,
            "is_decoy": True,
        },
        {
            "query_id": "q2",
            "reference_id": "r2-wrong",
            "inchikey": "CCCCCCCCCCCCCC-CCCCCCCCCC-N",
            "score": 0.95,
            "is_decoy": False,
        },
        {
            "query_id": "q2",
            "reference_id": "r2-true",
            "inchikey": "BBBBBBBBBBBBBB-BBBBBBBBBB-N",
            "score": 0.80,
            "is_decoy": False,
        },
        {
            "query_id": "q5",
            "reference_id": "r5-wrong",
            "inchikey": "PPPPPPPPPPPPPP-BBBBBBBBBB-N",
            "score": 0.70,
            "is_decoy": False,
        },
        {
            "query_id": "q6",
            "reference_id": "r6-a",
            "inchikey": "AAAAAAAAAAAAAA-CCCCCCCCCC-N",
            "score": 0.90,
            "is_decoy": False,
        },
        {
            "query_id": "q6",
            "reference_id": "r6-z",
            "inchikey": "ZZZZZZZZZZZZZZ-BBBBBBBBBB-N",
            "score": 0.90,
            "is_decoy": False,
        },
        {
            "query_id": "q8",
            "reference_id": "r8-stereoisomer",
            "inchikey": "QQQQQQQQQQQQQQ-CCCCCCCCCC-N",
            "score": 0.85,
            "is_decoy": False,
        },
    ]


def test_known_answer_metrics_match_hand_calculation() -> None:
    from scripts.validation_benchmark import metrics

    queries = _known_answer_queries()
    rows = _known_answer_rows()
    result = metrics.evaluate(queries, rows)

    assert result["counts"]["attempted"] == 8
    assert result["counts"]["eligible"] == 7
    assert result["counts"]["excluded"] == 1
    assert result["counts"]["successfully_scored"] == 6
    assert result["counts"]["calls"] == 5
    assert result["counts"]["correct_top1"] == 1
    assert result["counts"]["false_matches"] == 4
    assert result["counts"]["missed_matches"] == 4
    assert result["counts"]["candidate_rows"] == 9
    assert result["counts"]["target_candidate_rows"] == 8
    assert result["counts"]["decoy_candidate_rows"] == 1
    assert result["counts"]["terminal_states"] == {
        "processing_failed_or_rejected": 1,
        "searched_with_qualified_target": 5,
        "searched_without_qualified_target": 2,
    }
    assert result["counts"]["eligible_terminal_states"] == {
        "processing_failed_or_rejected": 1,
        "searched_with_qualified_target": 5,
        "searched_without_qualified_target": 1,
    }
    assert result["closed_set"]["top1"] == {
        "numerator": 1,
        "denominator": 5,
        "value": 0.2,
    }
    assert result["closed_set"]["top5"] == {
        "numerator": 3,
        "denominator": 5,
        "value": 0.6,
    }
    assert result["closed_set"]["retrieval_coverage"]["value"] == 0.6
    assert result["closed_set"]["recall"]["value"] == 0.2
    assert result["open_set"]["false_assignment_rate"] == {
        "numerator": 1,
        "denominator": 2,
        "value": 0.5,
    }
    assert result["open_set"]["searched_rejection_rate"] == {
        "numerator": 1,
        "denominator": 2,
        "value": 0.5,
    }
    assert result["open_set"]["searched_abstention_rate"]["value"] == 0.5
    assert result["precision"] == {"numerator": 1, "denominator": 5, "value": 0.2}
    assert result["call_coverage"] == {
        "numerator": 5,
        "denominator": 7,
        "value": 5 / 7,
    }
    assert result["observed_fdp"] == {
        "numerator": 4,
        "denominator": 5,
        "value": 0.8,
    }

    connectivity = result["connectivity_endpoint"]
    assert connectivity["counts"]["correct_top1"] == 2
    assert connectivity["closed_set"]["top1"] == {
        "numerator": 2,
        "denominator": 5,
        "value": 0.4,
    }
    assert connectivity["closed_set"]["top5"] == {
        "numerator": 4,
        "denominator": 5,
        "value": 0.8,
    }
    assert connectivity["precision"] == {
        "numerator": 2,
        "denominator": 5,
        "value": 0.4,
    }
    assert connectivity["observed_fdp"] == {
        "numerator": 3,
        "denominator": 5,
        "value": 0.6,
    }

    outcomes = {outcome["query_id"]: outcome for outcome in result["outcomes"]}
    assert outcomes["q1"]["distinct_candidate_structures"] == 1
    assert outcomes["q1"]["distinct_candidate_acquisitions"] == 2
    assert outcomes["q2"]["true_structure_rank"] == 2
    assert outcomes["q3"]["terminal_state"] == "processing_failed_or_rejected"
    assert outcomes["q3"]["first_loss_stage"] == "minimum_peak_count"
    assert outcomes["q4"]["terminal_state"] == "searched_without_qualified_target"
    assert outcomes["q4"]["called"] is False
    assert outcomes["q4"]["first_loss_stage"] == (
        "candidate_generation_or_gates_unresolved"
    )
    assert outcomes["q5"]["called"] is True
    assert outcomes["q5"]["correct_top1"] is False
    # Equal scores order lexicographically by identity, never by truth label.
    assert outcomes["q6"]["top_structure"] == "AAAAAAAAAAAAAA-CCCCCCCCCC-N"
    assert outcomes["q6"]["true_structure_rank"] == 2
    assert outcomes["q6"]["score_tie_at_best"] is True
    # Full-key and connectivity endpoints remain separate.
    assert outcomes["q8"]["true_structure_rank"] is None
    connectivity_outcomes = {
        outcome["query_id"]: outcome for outcome in connectivity["outcomes"]
    }
    assert connectivity_outcomes["q8"]["true_structure_rank"] == 1
    assert connectivity_outcomes["q8"]["correct_top1"] is True


def test_metric_reporting_is_deterministic_and_zero_denominators_are_unavailable() -> (
    None
):
    from scripts.validation_benchmark import metrics

    queries = _known_answer_queries()
    rows = _known_answer_rows()
    first = metrics.evaluate(queries, rows)
    second = metrics.evaluate(queries, list(reversed(rows)))
    assert first == second
    assert json.dumps(first, sort_keys=True) == json.dumps(second, sort_keys=True)

    empty = metrics.evaluate([], [])
    for rate in (
        empty["closed_set"]["top1"],
        empty["closed_set"]["top5"],
        empty["closed_set"]["retrieval_coverage"],
        empty["closed_set"]["recall"],
        empty["open_set"]["false_assignment_rate"],
        empty["open_set"]["searched_rejection_rate"],
        empty["open_set"]["searched_abstention_rate"],
        empty["precision"],
        empty["call_coverage"],
        empty["observed_fdp"],
    ):
        assert rate == {"numerator": 0, "denominator": 0, "value": None}
    assert empty["counts"]["attempted"] == 0
    assert empty["counts"]["candidate_rows"] == 0
    assert empty["counts"]["terminal_states"] == {}
    assert empty["score_distributions"]["targets"]["count"] == 0
    assert empty["matched_peak_distributions"]["targets"]["count"] == 0


def test_entire_file_failure_still_has_one_terminal_state_per_query() -> None:
    from scripts.validation_benchmark import metrics

    queries = [
        {
            "query_id": "q-present",
            "inchikey": "AAAAAAAAAAAAAA-BBBBBBBBBB-N",
            "connectivity": "AAAAAAAAAAAAAA",
            "eligible": True,
            "present": True,
            "state": "pipeline_failed",
            "reasons": [],
            "stratum": "s1",
        },
        {
            "query_id": "q-absent",
            "inchikey": "CCCCCCCCCCCCCC-BBBBBBBBBB-N",
            "connectivity": "CCCCCCCCCCCCCC",
            "eligible": True,
            "present": False,
            "state": "pipeline_failed",
            "reasons": [],
            "stratum": "s1",
        },
    ]
    result = metrics.evaluate(queries, [])
    assert result["counts"]["terminal_states"] == {"processing_failed_or_rejected": 2}
    assert result["counts"]["first_loss_stages"] == {"pipeline_execution": 2}
    assert result["counts"]["successfully_scored"] == 0
    assert result["closed_set"]["top1"] == {
        "numerator": 0,
        "denominator": 1,
        "value": 0.0,
    }
    assert result["open_set"]["false_assignment_rate"] == {
        "numerator": 0,
        "denominator": 1,
        "value": 0.0,
    }
    assert result["open_set"]["searched_abstention_rate"] == {
        "numerator": 0,
        "denominator": 0,
        "value": None,
    }
    assert result["precision"] == {
        "numerator": 0,
        "denominator": 0,
        "value": None,
    }
    assert result["call_coverage"] == {
        "numerator": 0,
        "denominator": 2,
        "value": 0.0,
    }


def test_sensitivity_challenge_query_is_retained_but_excluded_from_primary(
    tmp_path: Path,
) -> None:
    from scripts.validation_benchmark import dataset, dataset_validation, runner

    root = _build_dataset(tmp_path / "challenge")
    records = _read_jsonl(root / "records.jsonl")
    q_test = next(row for row in records if row["record_uid"] == "q-test")
    q_test["selection"] = {
        "disposition": "challenge",
        "reasons": ["potential_spectral_leakage"],
        "split": "test",
        "roles": ["query"],
    }
    _write_jsonl(root / "records.jsonl", records)
    selection = _read_jsonl(root / "selection.jsonl")
    selection[0]["counts"].update(
        {"eligible": 4, "excluded": 1, "challenge": 2, "imported": 7}
    )
    record_row = next(row for row in selection if row.get("record_uid") == "q-test")
    record_row["exclusion_reason"] = "potential_spectral_leakage"
    _write_jsonl(root / "selection.jsonl", selection)
    _refresh_manifest(root)
    report = dataset_validation.validate_dataset(root)
    assert report["valid"], report["errors"]
    assert report["counts"]["queries"] == 2
    assert report["counts"]["challenge"] == 2

    parameters = {
        "schema_version": 2,
        "arms": ["L0"],
        "processing": {
            "filter_by_mz": False,
            "filter_min_peaks": True,
            "min_peaks": 3,
            "repair_inchi_inchikey_smiles": False,
        },
        "similarity": {
            "enable_numba_prefilter": False,
            "fdr_threshold": 1.0,
            "min_matched_peaks": 3,
            "min_score": 0.6,
            "ms1_tolerance": 0.02,
            "ms2_tolerance": 0.02,
            "rt_tolerance": None,
        },
        "methods": [
            {
                "name": "cosine",
                "algorithm": "cosine",
                "overrides": {"search_domain": "identity"},
            }
        ],
    }
    summary = runner.run_frozen_dataset(
        root,
        parameters,
        dataset.manifest_digest(parameters),
        report["manifest_sha256"],
        tmp_path / "run",
    )
    arm = summary["runs"]["L0-cosine"]
    assert arm["metrics"]["counts"]["attempted"] == 2
    assert arm["metrics"]["counts"]["eligible"] == 1
    assert arm["metrics"]["counts"]["excluded"] == 1
    assert sum(arm["metrics"]["counts"]["terminal_states"].values()) == 2
    queries = {row["query_id"]: row for row in arm["queries"]}
    assert queries["q-test"]["eligible"] is False
    assert "potential_spectral_leakage" in queries["q-test"]["reasons"]


def test_contradictory_or_duplicate_accounting_is_rejected() -> None:
    from scripts.validation_benchmark import metrics

    queries = _known_answer_queries()
    rows = _known_answer_rows()
    contradictory = copy.deepcopy(queries)
    contradictory[0]["terminal_state"] = "searched_without_qualified_target"
    with pytest.raises(ValueError, match="Empty terminal state disagrees"):
        metrics.evaluate(contradictory, rows)
    duplicated = queries + [copy.deepcopy(queries[0])]
    with pytest.raises(ValueError, match="Repeated query identity"):
        metrics.evaluate(duplicated, rows)


def test_frozen_execution_enforces_validated_dataset_and_pins_provenance(
    tmp_path: Path,
) -> None:
    from scripts.validation_benchmark import dataset, dataset_validation, runner

    root = _build_dataset(tmp_path / "frozen")
    report = dataset_validation.require_valid_dataset(root)
    parameters = {
        "schema_version": 2,
        "arms": ["L0", "L50"],
        "processing": {
            "filter_by_mz": False,
            "filter_min_peaks": True,
            "min_peaks": 3,
            "repair_inchi_inchikey_smiles": False,
        },
        "similarity": {
            "enable_numba_prefilter": False,
            "fdr_threshold": 1.0,
            "min_matched_peaks": 3,
            "min_score": 0.6,
            "ms1_tolerance": 0.02,
            "ms2_tolerance": 0.02,
            "rt_tolerance": None,
        },
        "methods": [
            {
                "name": "cosine",
                "algorithm": "cosine",
                "overrides": {"search_domain": "identity"},
            },
            {
                "name": "modified_cosine",
                "algorithm": "modified_cosine",
                "overrides": {"search_domain": "identity"},
            },
        ],
    }
    parameters_digest = dataset.manifest_digest(parameters)
    output = tmp_path / "run"
    summary = runner.run_frozen_dataset(
        root,
        parameters,
        parameters_digest,
        report["manifest_sha256"],
        output,
    )
    assert summary["execution_status"] == "completed"
    assert set(summary["runs"]) == {
        "L0-cosine",
        "L0-modified_cosine",
        "L50-cosine",
        "L50-modified_cosine",
    }
    for name, arm_result in summary["runs"].items():
        assert arm_result["metrics"]["counts"]["attempted"] == 2
        assert sum(arm_result["metrics"]["counts"]["terminal_states"].values()) == 2
        provenance = arm_result["provenance"]
        assert provenance["input_mode"] == "frozen_dataset"
        assert provenance["dataset_manifest_sha256"] == report["manifest_sha256"]
        assert provenance["query_input_path"] == str((root / "queries.mgf").resolve())
        arm = name.split("-", 1)[0]
        assert provenance["library_input_path"] == str(
            (root / f"library-{arm}.msp").resolve()
        )
        assert provenance["query_sha256"] == _sha256(root / "queries.mgf")
    l0_queries = {
        row["query_id"]: row for row in summary["runs"]["L0-cosine"]["queries"]
    }
    l50_queries = {
        row["query_id"]: row for row in summary["runs"]["L50-cosine"]["queries"]
    }
    assert l0_queries["q-test"]["present"] is True
    assert l50_queries["q-test"]["present"] is False
    assert (output / "dataset_validation_report.json").exists()
    assert (
        json.loads((output / "summary.json").read_text())["dataset"][
            "dataset_manifest_sha256"
        ]
        == report["manifest_sha256"]
    )

    tampered = _build_dataset(tmp_path / "tampered")
    (tampered / "queries.mgf").write_text(
        (tampered / "queries.mgf").read_text() + "\n", encoding="utf-8"
    )
    rejected_output = tmp_path / "rejected-run"
    with pytest.raises(dataset_validation.DatasetValidationError):
        runner.run_frozen_dataset(
            tampered,
            parameters,
            parameters_digest,
            report["manifest_sha256"],
            rejected_output,
        )
    assert not rejected_output.exists()


def test_runner_arm_names_and_absent_library_guard() -> None:
    from scripts.validation_benchmark import dataset, runner

    selection = {"absent_groups": ["G1", "G2"]}
    assert runner._arm_absent_groups("present", selection) == set()
    assert runner._arm_absent_groups("L0", selection) == set()
    assert runner._arm_absent_groups("mixed", selection) == {"G1", "G2"}
    assert runner._arm_absent_groups("L50", selection) == {"G1", "G2"}
    with pytest.raises(ValueError, match="Unsupported frozen benchmark arm"):
        runner._arm_absent_groups("unknown", selection)

    record = dataset.read_record(
        Path(__file__).parent / "fixtures/massbank/MSBNK-Eawag-EA262601.txt"
    )
    with pytest.raises(ValueError, match="Truth-absent connectivity groups remain"):
        runner.run_arm(
            [record],
            [record],
            {"algorithm": "cosine", "fdr_threshold": 1.0},
            Path("/unused-should-not-be-created"),
            absent={record.connectivity},
        )
